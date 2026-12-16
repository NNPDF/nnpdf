#!/usr/bin/env python
"""
n3fit - performs fit using ml external frameworks
"""

import argparse
from contextlib import contextmanager
import logging
import os
import pathlib
import re
import shutil
import sys
import warnings

# TODO:
# The default backend is whatever the user sets as default for KERAS_BACKEND
# otherwise, it defaults to tensorflow. After this PR, it will be torch.
DEFAULT_BACKEND = os.environ.get("KERAS_BACKEND", "tensorflow")

# n3fit intentionally keeps its command-line output quiet.  These must be set
# before importing the fitting stack, which imports keras and may import tensorflow
os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
os.environ["ABSL_MIN_LOG_LEVEL"] = "3"
warnings.filterwarnings("ignore")


@contextmanager
def _suppress_native_stderr():
    """Hide the tensorflow startup diagnostics."""
    stderr_fd = sys.stderr.fileno()
    saved_stderr = os.dup(stderr_fd)
    try:
        with open(os.devnull, "w") as devnull:
            os.dup2(devnull.fileno(), stderr_fd)
        yield
    finally:
        os.dup2(saved_stderr, stderr_fd)
        os.close(saved_stderr)


import pandas as pd
from ruamel.yaml import error

from n3fit.io.input_utils import parse_debug_options
from n3fit.scripts.vp_setupfit import MD5_FILENAME, SetupFitError, _compute_fit_md5
from reportengine import colors
from reportengine.namespaces import NSList
from validphys.api import API
from validphys.app import App
from validphys.config import Config, ConfigError, Environment, EnvironmentError_
from validphys.core import FitSpec
from validphys.hyperoptplot import generate_dictionary
from validphys.loader import FallbackLoader, HyperscanNotFound
from validphys.utils import yaml_safe

loader = FallbackLoader()

log = logging.getLogger(__name__)

N3FIT_FIXED_CONFIG = dict(use_cuts='internal', use_t0=True, actions_=[], allow_legacy_names=False)

FIT_NAMESPACE = "datacuts::theory::fitting "
CLOSURE_NAMESPACE = "datacuts::theory::closuretest::fitting "

N3FIT_PROVIDERS = [
    "n3fit.performfit",
    "n3fit.n3fit_checks_provider",
    "validphys.results",
    "validphys.n3fit_data",
    "validphys.pseudodata",
    "validphys.covmats",
    "validphys.commondata",
]


RUNCARD_COPY_FILENAME = "filter.yml"
INPUT_FOLDER = "input"
TAB_FOLDER = "tables"


# Supress the arguments that we don't want the help of n3fit to show
# note that these would still be parsed by vp/reportengine
SUPPRESS = ["parallel", "no-parallel", "scheduler", "style", "format"]


class N3FitError(Exception):
    """Exception raised when n3fit cannot succeed and knows why"""

    pass


class N3FitEnvironment(Environment):
    """Container for information to be filled at run time"""

    def init_output(self):
        # check file exists, is a file, has extension.
        if not self.config_yml.exists():
            raise N3FitError("Invalid runcard. File not found.")
        else:
            if not self.config_yml.is_file():
                raise N3FitError("Invalid runcard. Must be a file.")

        # check if results folder exists
        self.output_path = pathlib.Path(self.output_path).absolute()

        # Verify vp-setupfit hash is consistent with the current fit configuration
        # before we touch anything in the output folder.
        self._verify_setupfit_md5()

        if not (self.output_path / "nnfit").is_dir():
            if not re.fullmatch(r"[\w.\-]+", self.output_path.name):
                raise N3FitError("Invalid output folder name. Must be alphanumeric.")
            try:
                self.output_path.mkdir(exist_ok=True)
                (self.output_path / "nnfit").mkdir(exist_ok=True)
            except OSError as e:
                raise EnvironmentError_(e) from e

            try:
                shutil.copy2(self.config_yml, self.output_path / RUNCARD_COPY_FILENAME)
            except shutil.SameFileError:
                pass

        # create output folder for the fit
        self.replica_path = self.output_path / "nnfit"
        for replica in self.replicas:
            path = self.replica_path / f"replica_{replica}"
            log.info(f"Creating replica output folder in {path}")
            try:
                path.mkdir(exist_ok=True)
            except OSError as e:
                raise EnvironmentError_(e) from e

        # place tables in last replica path, folder already exists.
        self.table_folder = path

        # make lockfile input inside of replica folder
        # avoid conflict with setupfit
        self.input_folder = self.replica_path / INPUT_FOLDER
        self.input_folder.mkdir(exist_ok=True)

    def _verify_setupfit_md5(self):
        if self.skip_md5_check:
            log.warning("Skipping md5 check against vp-setupfit (--skip-md5-check is set).")
            return

        md5_path = self.output_path / MD5_FILENAME
        if not md5_path.exists():
            raise N3FitError(
                f"{MD5_FILENAME} file not found at {md5_path}. "
                "Run vp-setupfit on this runcard before n3fit."
            )
        stored = md5_path.read_text().strip()
        try:
            current = _compute_fit_md5(self.config_yml, self.output_path)
        except SetupFitError as e:
            raise N3FitError(f"Failed to compute current fit md5: {e}") from e
        if stored != current:
            raise N3FitError(
                f"md5 mismatch in {self.output_path}: stored {stored} != current {current}. "
                "The runcard changed since vp-setupfit was run. Re-run vp-setupfit (or pass "
                "--skip-md5-check to override this check if this is the desired behaviour)."
            )

    @classmethod
    def ns_dump_description(cls):
        return {
            "replicas": "The MC replica number/s",
            "replica_path": "The replica output path",
            "output_path": "The runcard name",
            "hyperopt": "The hyperopt flag",
            **super().ns_dump_description(),
        }


class N3FitConfig(Config):
    """Specialization for yaml parsing"""

    @classmethod
    def from_yaml(cls, o, *args, **kwargs):
        try:
            file_content = yaml_safe.load(o)
        except error.YAMLError as e:
            raise ConfigError(f"Failed to parse yaml file: {e}")
        if not isinstance(file_content, dict):
            raise ConfigError(
                f"Expecting input runcard to be a mapping, not '{type(file_content)}'."
            )

        if file_content.get('closuretest') is not None:
            namespace = CLOSURE_NAMESPACE
        else:
            namespace = FIT_NAMESPACE

        N3FIT_FIXED_CONFIG['actions_'].append(namespace + "performfit")

        if fps := file_content["fitting"].get("savepseudodata", True):
            if fps != True:
                raise TypeError(f"fitting::savepseudodata is neither True nor False ({fps})")

            training_action = namespace + "replicas_training_pseudodata"
            validation_action = namespace + "replicas_validation_pseudodata"
            all_data_action = namespace + "replicas_pseudodata"

            N3FIT_FIXED_CONFIG['actions_'].extend(
                (training_action, validation_action, all_data_action)
            )

        if thconfig := file_content.get('fiatlux'):
            N3FIT_FIXED_CONFIG['fiatlux'] = thconfig
        else:
            N3FIT_FIXED_CONFIG['fiatlux'] = None

        if thconfig := file_content.get('positivity_bound'):
            N3FIT_FIXED_CONFIG['positivity_bound'] = thconfig
        else:
            N3FIT_FIXED_CONFIG['positivity_bound'] = None

        # Theorycovmat flags and defaults
        N3FIT_FIXED_CONFIG['use_thcovmat_in_fitting'] = False
        N3FIT_FIXED_CONFIG['use_thcovmat_in_sampling'] = False
        if (thconfig := file_content.get('theorycovmatconfig')) is not None:
            N3FIT_FIXED_CONFIG['use_thcovmat_in_fitting'] = thconfig.get(
                'use_thcovmat_in_fitting', True
            )
            N3FIT_FIXED_CONFIG['use_thcovmat_in_sampling'] = thconfig.get(
                'use_thcovmat_in_sampling', True
            )
            N3FIT_FIXED_CONFIG['point_prescriptions'] = thconfig.get('point_prescriptions')
            N3FIT_FIXED_CONFIG['user_covmat_path'] = thconfig.get('user_covmat_path')
            # vp-setupfit has already written the theory-covmat CSV. n3fit
            # should load it instead of rebuilding from scratch.
            N3FIT_FIXED_CONFIG['load_thcovmat_from_file'] = True

        # We have the risk of some keras, with its default backend, being already imported by
        # vp or reportengine before reaching this point.
        # But we don't want to check here by importing it ourselves.
        # TODO: find a solution to this egg and chicken problem
        backend = file_content.get("keras_backend", DEFAULT_BACKEND)
        # Check whether the backend in the runcard (if any) is the same as in the environment
        environ_backend = os.environ.get("KERAS_BACKEND")
        if environ_backend is not None and environ_backend != backend:
            raise ConfigError(
                f"If you want to run with {environ_backend}, make sure it is set in the runcard as `keras_backend:{environ_backend}`"
            )
        os.environ["KERAS_BACKEND"] = backend

        file_content.update(N3FIT_FIXED_CONFIG)
        return cls(file_content, *args, **kwargs)

    def produce_fit(self):
        """Produces a FitSpec which points at the current fit, to load
        fit_commondata from.
        """
        fitpath = self.environment.output_path
        return FitSpec(fitpath.name, fitpath)

    def parse_fakedata(self, fakedata: bool):
        """Parses the `fakedata` key from the closuretest namespace, if True then
        use generated closure test in fit
        """
        if fakedata:
            log.warning("using filtered closure data")
            if not (self.environment.output_path / 'filter').is_dir():
                raise ConfigError(
                    "Could not find filter result at "
                    f"{self.environment.output_path/'filter'} "
                    "to load commondata from. Did you run filter on the "
                    "runcard?"
                )
        return fakedata

    def produce_use_fitcommondata(self, fakedata):
        """Produces the `use_fitcommondata` key from the `fakedata` key in
        `closuretest` namespace
        """
        return fakedata

    def parse_debug_options(self, debug_options=None):
        """Parses the ``debug_options`` dictionary in the runcard, and applies the logging level.

        Note that any logging that occurs before reportengine uses the n3fit
        parser will by necessity ignore these settings.
        It is understood that, when ``debug_options`` is present, the user wants those options
        to override any other options (including reportengine CLI options)

        Parameters
        ----------
            debug_options: None, dict
                the raw ``debug_options`` dictionary from the runcard

        Returns
        -------
            debug_options: :class:`n3fit.io.input_utils.DebugOptions`
                parsed options with the ``log_level``, ``printeach``, ``timer``
                and ``print_logs`` fields filled with defaults
        """
        doptions = parse_debug_options(debug_options)
        if "log_level" in debug_options:
            # If log level is not explicitly found in the dictionary, keep whatever status we have
            logging.getLogger().setLevel(doptions.logger_level)
        return doptions

    def produce_kfold_parameters(self, kfold=None, hyperopt=None):
        """Return None even if there are kfolds in the runcard if the hyperopt flag is not active"""
        if hyperopt is not None:
            return kfold
        return None

    def produce_kpartitions(self, kfold_parameters):
        if kfold_parameters:
            partitions = kfold_parameters["partitions"]
            # Note that one of the partitions could be empty ([]) or, by yaml usual notation, None
            for partition in partitions:
                if partition["datasets"] is None:
                    partition["datasets"] = []
            return partitions
        return None

    def produce_hyperscanner(self, parameters, hyperscan_config=None, hyperopt=None):
        """For a hyperparameter scan to be run, a hyperscanner must be
        constructed from the original hyperscan_config"""
        # This needs to be imported here because it needs Tensorflow and n3fit
        from n3fit.hyper_optimization.hyper_scan import HyperScanner

        if hyperscan_config is None or hyperopt is None:
            return None

        extra_args = {"backend": hyperscan_config.pop("backend", "hyperopt")}

        if self.environment.parallel_hyperopt:
            hyperscan_config.update({'parallel': 'true'})

            db_path = (
                self.environment.output_path / "nnfit" / "replica_1" / self.environment.db_name
            )
            extra_args.update(
                {
                    "db_host": self.environment.db_host,
                    "db_port": self.environment.db_port,
                    "db_path": db_path,
                }
            )
        return HyperScanner(parameters, hyperscan_config, **extra_args)

    def parse_trial_specs(self, trial_specs):
        return trial_specs

    def produce_trials(self, trial_specs={}):
        """Read the input hyperscan and produce a dictionary containing
        the settings of the best trials.

        The trial specs can include overrides as a dict, e.g.::

            epochs: 500

        such that the value for the number of epochs will be 500 for all trials.
        """

        if not trial_specs:
            return {}

        try:
            hyperscan = loader.check_hyperscan(trial_specs['hyperscan'])
        except HyperscanNotFound as e:
            log.warning(e)
        dict_trials = generate_dictionary(hyperscan.tries_files[1].parent, "average")
        hyperopt_dataframe = pd.DataFrame(dict_trials)
        n_termalization = trial_specs['thermalization']
        n_best = trial_specs['number_of_trials']
        best = (
            hyperopt_dataframe[n_termalization:].sort_values('loss')[:n_best].to_dict(orient='list')
        )
        best['number_of_trials'] = n_best

        for key, setting in trial_specs.get("override", {}).items():
            best[key] = [setting] * n_best
        return best


class N3FitApp(App):
    """The class which parsers and performs the fit"""

    environment_class = N3FitEnvironment
    config_class = N3FitConfig

    def __init__(self, name="n3fit", providers=N3FIT_PROVIDERS):
        super().__init__(name=name, providers=providers)

    @property
    def argparser(self):
        parser = super().argparser

        for argo in SUPPRESS:
            parser.add_argument(f"--{argo}", help=argparse.SUPPRESS)

        parser.add_argument(
            "-o", "--output", help="Output folder and name of the fit", default=None
        )

        def check_positive(value):
            ivalue = int(value)
            if ivalue <= 0:
                raise argparse.ArgumentTypeError("%s is an invalid positive int value." % value)
            return ivalue

        parser.add_argument("--hyperopt", help="Enable hyperopt scan", default=None, type=int)
        parser.add_argument(
            "--parallel-hyperopt",
            help="Enable hyperopt run in parallel with MongoDB",
            action="store_true",
        )
        parser.add_argument(
            "--db-host", help="MongoDB host, if not given the hostname of the computer will be used"
        )
        parser.add_argument("--db-port", help="MongoDB port", default=27017, type=int)
        parser.add_argument("--db-name", help="MongoDB dataset name", default="hyperopt-db")
        parser.add_argument("replica", help="MC replica number", type=check_positive)
        parser.add_argument(
            "-r",
            "--replica_range",
            help="End of the range of replicas to compute",
            type=check_positive,
        )
        parser.add_argument(
            "--skip-md5-check",
            help="Skip the integrity check against the md5 written by vp-setupfit.",
            action="store_true",
            default=False,
        )
        return parser

    def get_commandline_arguments(self, cmdline=None):
        args = super().get_commandline_arguments(cmdline)

        # Validate dependencies related to the --hyperopt argument
        if args["hyperopt"] is None and args["parallel_hyperopt"]:
            raise argparse.ArgumentError(
                None, "The --parallel-hyperopt option requires --hyperopt to be set."
            )

        if args["output"] is None:
            args["output"] = pathlib.Path(args["config_yml"]).stem
        return args

    def run(self):
        try:
            self.environment.config_yml = pathlib.Path(self.args["config_yml"]).absolute()
            replica = self.args["replica"]
            if self.args["replica_range"]:
                replicas = list(range(replica, self.args["replica_range"] + 1))
            else:
                replicas = [replica]
            self.environment.replicas = NSList(replicas, nskey="replica")
            self.environment.hyperopt = self.args["hyperopt"]
            self.environment.parallel_hyperopt = self.args["parallel_hyperopt"]
            self.environment.db_host = self.args["db_host"]
            self.environment.db_port = self.args["db_port"]
            self.environment.db_name = self.args["db_name"]
            self.environment.skip_md5_check = self.args["skip_md5_check"]
            with _suppress_native_stderr():
                super().run()
        except N3FitError as e:
            log.error(f"Error in n3fit:\n{e}")
            sys.exit(1)
        except Exception as e:
            log.critical(f"Bug in n3fit ocurred. Please report it.")
            print(colors.color_exception(e.__class__, e, e.__traceback__), file=sys.stderr)
            sys.exit(1)


def main():
    a = N3FitApp()
    a.main()


if __name__ == "__main__":
    main()
