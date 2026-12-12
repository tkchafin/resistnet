import json
import os
import pickle
import tempfile
import traceback
import random
import pandas as pd
import numpy as np
from queue import Empty
from hyperopt import tpe, Trials, hp, space_eval
from hyperopt.base import Domain
from multiprocessing import Process, Queue
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages

from resistnet.resistance_network import ResistanceNetwork
from resistnet.resistance_network import ResistanceNetworkWorker
from resistnet.samc_network import ResistanceNetworkSAMC
from resistnet.samc_network import ResistanceNetworkSAMCWorker
from resistnet.coalescent_network import ResistanceNetworkCoalescent
from resistnet.coalescent_network import ResistanceNetworkCoalescentWorker
from resistnet.samc_network import MIN_FLOW
from resistnet.report import write_pairwise_table
from resistnet.hall_of_fame import HallOfFame


class ModelRunner:
    """
    Class to handle running the model search for a ResistNet model.

    Attributes:
        seed (int): Seed for random number generator.
        resistance_network (ResistanceNetwork): An instance of
                                                ResistanceNetwork or subclass.
        verbose (bool): Flag to control verbosity of output.
        task_queue (Queue): Queue for tasks.
        result_queue (Queue): Queue for results.
        workers (list): List of worker processes.
        bests (HallOfFame): Hall of fame for best models.
        logger (list): List to store logging information.
    """

    def __init__(self, resistance_network, seed=1234, verbose=True):
        """
        Initializes a ModelRunner with a given resistance network, seed, and
        verbosity.

        Args:
            resistance_network (ResistanceNetwork or subclass): The resistance
                                                          network to optimize.
            seed (int): Seed for random number generator.
            verbose (bool): Flag to control verbosity of output.
        """
        self.seed = seed
        self.resistance_network = resistance_network
        self.verbose = verbose

        self.task_queue = Queue()
        self.result_queue = Queue()
        self.workers = []
        self._worker_args_file = None
        self.bests = None  # model hall of fame
        self.logger = list()

        self.awsum = None
        self.only_keep = None
        self.use_full = None
        self.report_all = None
        self.fitmetric = None
        self.fixed_params = None

        self.fixWeight = None
        self.fixShape = None
        self.transforms = None    # transformation codes searched (None: 0-8)
        self.fixAsym = False
        self.fixFlow = False
        self.min_weight = None
        self.max_shape = None

        self.num_attributes = getattr(
            resistance_network, "num_attributes", 4
        )
        # Standard model: each model also has a maximum resistance per km
        # (after the variables' attributes)
        self.per_km = self.num_attributes == 4

        random.seed(self.seed)
        np.random.seed(self.seed)

    def build_ensemble(self, bests, awsum=0.95, only_keep=True, use_full=False,
                       out=None, threads=1, verbose=True):
        """
        Builds the ensemble model from the best models.

        Args:
            bests: Best models.
            awsum (float): The Akaike weight sum threshold.
            only_keep (bool): Flag to keep only certain models.
            out: Output parameter.
            threads (int): Number of parallel threads.
            verbose (bool): Verbose output flag.
        """
        try:
            self.awsum = awsum
            self.only_keep = only_keep
            self.use_full = use_full
            self.verbose = verbose
            self.bests = bests
            self.report_all = False

            # Initialise workers
            self.start_workers(threads)

            # Compute ensemble model
            self.run_output(out, verbose, plot=True)

        finally:
            # Terminate processes
            self.terminate_workers()

    def run_output(self, out=None, verbose=True, plot=True):
        """
        Runs the output routine for the model.

        Args:
            out: Output parameter.
            verbose (bool): Verbose output flag.
            plot (bool): Flag to enable or disable plotting.
        """
        # Reference models (if genetic distances present), so that each
        # model's AIC difference from them can be reported
        null = None
        if self.resistance_network._gendist is not None:
            null = self.resistance_network.evaluate_null_model(out)
            if null is not None:
                self.bests.reference_deltas(null)

        # Various calculations and print/write operations
        self.bests.use_full = self.use_full
        self.bests.delta_aic()
        self.bests.akaike_weights()
        self.bests.cumulative_akaike(threshold=self.awsum)
        self.bests.relative_variable_importance(not self.only_keep)
        self.bests.model_average_weights(not self.only_keep)

        # Effective direction of the best model's directional variables
        if isinstance(self.resistance_network, ResistanceNetworkSAMC):
            best = self.bests.getHOF().iloc[0]
            self.bests.effective_direction = (
                self.resistance_network.effective_directions(
                    self._row_individual(best)))
        # Shares of the best model's resistance per km due to distance and
        # to each variable (standard model per km)
        elif self.per_km:
            best = self.bests.getHOF().iloc[0]
            self.bests.contribution = self.resistance_network.contributions(
                self._row_individual(best))

        # Printing and writing the results
        if verbose:
            self.bests.printHOF()
            self.bests.printRVI()
            self.bests.printMAW()

        if out:
            self.bests.writeMAW(out)
            self.bests.writeRVI(out)
            self.bests.writeBest(out)
            # Plotting, if enabled
            if plot:
                self.bests.plot_ICprofile(out)
                self.bests.plotMetricPW(out)
                self.bests.plotVariableImportance(out)

            # Writing Hall of Fame to file, and the models' specifications
            self.bests.writeModelSummary(out)
            self.write_model_specs(out)

        # Writing log of fitnesses
        if out and len(self.logger) > 0:
            logDF = pd.DataFrame(self.logger,
                                 columns=[
                                     "Generation", "Worst", "Best", "Mean",
                                     "Stdev"
                                     ]
                                 )
            logDF.to_csv(
                f"{out}.FitnessLog.tsv", sep="\t", header=True, index=False
            )

        # Get results for best models and model-averaged (only written out),
        # and every pair of sites' genetic and model distances
        if out:
            self.model_average(out, plot)
            if self.resistance_network._gendist is not None:
                write_pairwise_table(self.resistance_network, out)

        # Reference models
        if null is not None and verbose:
            print("\nReference models:")
            with pd.option_context(
                'display.max_rows', None, 'display.max_columns', None
            ):
                print(null)

    def _row_individual(self, row):
        """
        The model specification (as for evaluate()) of a Hall of Fame row,
        built by name in the order the workers expect.
        """
        individual = []
        for var in self.resistance_network._predictors.columns:
            individual.extend([
                row[var], row[f"{var}_weight"], row[f"{var}_trans"],
                row[f"{var}_shape"]
            ])
            if self.num_attributes == 5:
                individual.append(row[f"{var}_asym"])
        if self.num_attributes == 5:
            individual.append(row["max_resistance"])
            individual.append(row.get("flow", 0.0))
        elif self.per_km:
            individual.append(row["max_resistance"])
        return individual

    def write_model_specs(self, out):
        """
        Writes {out}.modelSpec.json: each Hall of Fame model (best first)
        with the constants needed to apply it to other networks (see
        model_spec() and resistnet.predict).

        Args:
            out (str): Output file base name.
        """
        net = self.resistance_network
        models = []
        hof = self.bests.getHOF()
        for rank, (_, row) in enumerate(hof.iterrows(), start=1):
            spec = net.model_spec(self._row_individual(row))
            spec.update({"rank": rank, "aic": float(row["aic"]),
                         "akaike_weight": float(row["akaike_weight"])})
            models.append(spec)
        with open(f"{out}.modelSpec.json", "w") as fh:
            json.dump({
                "format": "resistnet model specification",
                "version": 1,
                "reachid_col": net.reachid_col,
                "length_col": net.length_col,
                "models": models
            }, fh, indent=1)

    def model_average(self, out="", plot=True):
        """
        Performs model averaging on a set of resistance models.

        Args:
            out (str): Output file base name.
            plot (bool): Flag to enable or disable plotting.
        """
        # Build model list and run Circuitscape on each model
        models = []
        mod_num = 0
        weights = {}
        hof = self.bests.getHOF(only_keep=self.only_keep)
        for _, row in hof.iterrows():
            models.append([mod_num, self._row_individual(row)])
            weights[mod_num] = row["akaike_weight"]
            mod_num += 1

        if self.verbose:
            print("\nModel-averaging across", mod_num, "resistance models...")

        # Evaluate models in parallel
        for model in models:
            self.task_queue.put(('output', model[0], model[1]))

        # Retrieve model results
        model_results = []
        for _ in range(len(models)):
            mod_num, result, multi = self.result_queue.get()
            model_results.append([mod_num, result, multi])

        # Model averaging with Akaike weights
        edge_avg = None
        matrix_avg = np.zeros(
            shape=(len(self.resistance_network._points_labels),
                   len(self.resistance_network._points_labels))
            )

        for m in model_results:
            model_num = m[0]
            matrix_r = m[1]
            edge_r = m[2]

            if matrix_r is None or edge_r is None:
                print(f"WARNING: Model {model_num} failed to evaluate; "
                      "excluded from model-averaging")
                continue

            # Get weighted contributions to average model
            weight = hof.iloc[model_num]["akaike_weight"]
            if edge_avg is None:
                edge_avg = edge_r * weight
            else:
                edge_avg = np.add(edge_avg, edge_r * weight)
            if matrix_r is not None:
                matrix_avg += matrix_r * weight

            if model_num == 0:
                oname = f"{out}.Model-Best"
                self.resistance_network.output_and_plot_model(
                    oname, matrix_r, edge_r
                )

            if self.report_all:
                oname = f"{out}.Model-{model_num}"
                self.resistance_network.output_and_plot_model(
                    oname, matrix_r, edge_r
                )
        oname = f"{out}.Model-Average"
        self.resistance_network.output_and_plot_model(
            oname, matrix_avg, edge_avg
        )

    def parse_fixed_params(self, fixed_params):
        if isinstance(fixed_params, dict):
            self.fixed_params = fixed_params
        else:
            try:
                df = pd.read_csv(fixed_params, sep='\t')
                # Check if the DataFrame has a fitness column
                if 'fitness' in df.columns:
                    # e.g. .univariateFitness.tsv (higher fitness is better)
                    best_params = dict()
                    for var in df["variable"].unique():
                        var_df = df[df['variable'] == var]
                        best = var_df.loc[
                            var_df['fitness'] == var_df['fitness'].max()]
                        best = best.sort_values(
                            by=['shape', 'transform']).iloc[0]
                        best_params[var] = {
                            'transform': best['transform'],
                            'shape': best['shape']
                        }
                        self.fixed_params = best_params
                else:
                    # Assume file contains correct columns
                    self.fixed_params = df.set_index(
                        'variable').to_dict('index')
            except Exception as e:
                print(f"Failed to read fixed parameters: {e}")
                raise

    def write_fixed_params(self, out):
        data = []
        for var_name, params in self.fixed_params.items():
            shape = params.get("shape", np.nan)
            transform = params.get("transform", np.nan)
            data.append({
                "variable": var_name,
                "shape": shape,
                "transform": transform
            })
        df = pd.DataFrame(data)
        df.to_csv(out, index=False, sep="\t")

    def terminate_workers(self):
        """
        Terminates all worker processes.
        """
        # Send a termination signal to each worker
        for _ in self.workers:
            self.task_queue.put(("END", None, None))

        # Wait for all worker processes to complete
        for worker in self.workers:
            worker.join()
        self.workers = []

        if self._worker_args_file is not None:
            try:
                os.remove(self._worker_args_file)
            except OSError:
                pass
            self._worker_args_file = None

        if self.verbose:
            print("\nAll worker processes have been terminated\n")

    def start_workers(self, threads):
        """
        Starts worker processes for parallel task execution.

        Args:
            threads (int): The number of worker threads to start.
        """
        if self.verbose:
            print()

        # get worker type
        # NOTE: THe order is important here, have to do subclass before
        # parent check (since both will return true)
        if isinstance(self.resistance_network, ResistanceNetworkCoalescent):
            worker_type = "coalescent"
        elif isinstance(self.resistance_network, ResistanceNetworkSAMC):
            worker_type = "samc"
        elif isinstance(self.resistance_network, ResistanceNetwork):
            worker_type = "base"
        else:
            raise ValueError("Could not set worker type")

        # Pass only necessary and picklable information. It is written once
        # to a temporary file that each worker reads after starting: passed
        # directly, each Process.start() blocks until that worker has
        # imported its modules (the arguments are larger than the pipe
        # buffer), so the workers would start one after another
        worker_args = {
            'worker_type': worker_type,
            'network': self.resistance_network.network,
            'pop_agg': self.resistance_network.pop_agg,
            'reachid_col': self.resistance_network.reachid_col,
            'length_col': self.resistance_network.length_col,
            'variables': self.resistance_network.variables,
            'agg_opts': self.resistance_network.agg_opts,
            'inc': self.resistance_network._inc,
            'point_coords': self.resistance_network._point_coords,
            'points_names': self.resistance_network._points_names,
            'points_snapped': self.resistance_network._points_snapped,
            'points_labels': self.resistance_network._points_labels,
            'predictors': self.resistance_network._predictors,
            'edge_order': self.resistance_network._edge_order,
            'gendist': self.resistance_network._gendist,
            "fitmetric": self.fitmetric,
            "fixWeight": self.fixWeight,
            "fixShape": self.fixShape,
            "min_weight": self.min_weight,
            "max_shape": self.max_shape
        }
        if worker_type == "base":
            net = self.resistance_network
            worker_args['lengths'] = getattr(net, "_lengths", None)
            worker_args['max_resist'] = getattr(net, "max_resist", 1000)
            worker_args['fix_resist'] = getattr(net, "fix_resist", None)
        if worker_type in ("samc", "coalescent"):
            worker_args['adj'] = self.resistance_network._adj
            worker_args['origin'] = self.resistance_network._origin
            worker_args['fixAsym'] = self.fixAsym
            worker_args['max_resist'] = self.resistance_network.max_resist
            worker_args['fix_resist'] = self.resistance_network.fix_resist
            worker_args['max_flow'] = self.resistance_network.max_flow
            worker_args[
                'allSymmetric'
                ] = self.resistance_network.allSymmetric
            worker_args['lattice'] = self.resistance_network._lattice
            worker_args['site_states'] = self.resistance_network._site_states
            worker_args['R_lat'] = self.resistance_network._R_lat
            worker_args['cell_km'] = self.resistance_network.cell_km
            worker_args['absorption'] = self.resistance_network.absorption
            worker_args['pairs'] = self.resistance_network.pairs
        if worker_type == "coalescent":
            worker_args['density_k'] = getattr(self.resistance_network,
                                               "density_k", 0)

        fd, self._worker_args_file = tempfile.mkstemp(
            prefix="resistnet_worker_", suffix=".pkl")
        with os.fdopen(fd, "wb") as fh:
            pickle.dump(worker_args, fh, protocol=pickle.HIGHEST_PROTOCOL)

        for i in range(threads):
            worker_seed = self.seed + i
            if self.verbose:
                print(f"Starting worker {i} with seed {worker_seed}")
            worker_process = Process(
                target=self.worker_task,
                args=(self.task_queue, self.result_queue,
                      self._worker_args_file, worker_seed)
            )
            worker_process.start()
            self.workers.append(worker_process)
        if self.verbose:
            print()

    @staticmethod
    def worker_task(task_queue, result_queue, worker_args, seed):
        """
        Static method to handle worker tasks for parallel processing.

        Args:
            task_queue (Queue): The queue from which tasks are retrieved.
            result_queue (Queue): The queue to which results are put.
            worker_args (str or dict): Arguments required for creating a
                                worker instance, or the path of a pickle file
                                holding them.
            seed (int): The seed value for random number generation.
        """
        random.seed(seed)
        np.random.seed(seed)

        try:
            if isinstance(worker_args, str):
                with open(worker_args, "rb") as fh:
                    worker_args = pickle.load(fh)
            worker_type = worker_args.pop('worker_type', 'base')
        except Exception:
            traceback.print_exc()
            worker_args, worker_type = None, None
        try:
            if worker_type == "base":
                worker = ResistanceNetworkWorker(**worker_args)
            elif worker_type == "samc":
                worker = ResistanceNetworkSAMCWorker(**worker_args)
            elif worker_type == "coalescent":
                worker = ResistanceNetworkCoalescentWorker(**worker_args)
            else:
                raise ValueError("Worker type not implemented")
        except Exception:
            # Keep answering tasks (as failures) so the parent doesn't hang
            traceback.print_exc()
            worker = None

        while True:
            try:
                task, id, data = task_queue.get()
            except Empty:
                continue
            if task == "END":
                break
            try:
                if worker is None:
                    raise RuntimeError("Worker failed to initialise")
                if task == "evaluate":
                    fitness, res = worker.evaluate(data)
                    if res:
                        result_queue.put((id, fitness, res[0:4]))
                    else:
                        result_queue.put((id, fitness, None))
                elif task == "output":
                    r, multi = worker.model_output(data)
                    result_queue.put((id, r, multi))
            except Exception:
                # Always return a result, otherwise the parent process
                # blocks forever waiting on result_queue
                traceback.print_exc()
                if task == "evaluate":
                    result_queue.put((id, float('-inf'), None))
                else:
                    result_queue.put((id, None, None))

    def optimise_univariate(self, fitmetric="aic", threads=1,
                            min_weight=0.0, max_shape=None,
                            out=None, plot=True, verbose=True,
                            transforms=None):
        """
        Performs a grid search over transformations and shapes for each
        variable to find the optimal settings, using the given configuration
        parameters.

        Args:
            threads (int): Number of parallel processes to use.
            max_shape (int): Maximum shape value to consider in the grid search
            verbose (bool): Enable verbose output during the process.
            fitmetric (str): Fitness metric to be used for evaluating models.
            out (str or None): If provided, saves the detailed results to a
                               DataFrame with optional PDF plots
            transforms (sequence or None): Transformation codes to search
                               (default all, 0-8).

        Returns:
            dict: A dictionary containing the best transform and shape
                parameters for each variable.
        """

        try:
            self.fitmetric = fitmetric
            self.min_weight = min_weight
            self.max_shape = max_shape
            self.verbose = verbose

            if self.verbose:
                print("Starting univariate optimisation...")

            # Initialise workers
            self.start_workers(threads)

            best_params = dict()
            results_data = []

            # Define the range for transformations and shapes
            trans_range = list(transforms) if transforms else range(0, 9)
            shape_range = range(1, max_shape+1) if max_shape else range(1, 101)

            # Iterate over each variable individually
            for var in self.resistance_network.variables:

                if self.verbose:
                    print("Performing grid search for", var)

                # Create models and distribute tasks
                for t in trans_range:
                    for s in shape_range:
                        weight = 1.0
                        model = [0] * (
                            len(self.resistance_network.variables) *
                            self.num_attributes)
                        index_var = self.resistance_network.variables.index(
                            var)
                        model[
                            index_var * self.num_attributes:index_var *
                            self.num_attributes + self.num_attributes
                        ] = [1, weight, t, s] + [0] * (
                            self.num_attributes - 4)
                        model_index = f"{var};{t};{s}"
                        self.task_queue.put(('evaluate', model_index, model))

                # Collect fitness results and update best parameters
                for _ in range(len(trans_range) * len(shape_range)):
                    model_index, fitness, _ = self.result_queue.get()
                    var, t, s = model_index.split(';')
                    t, s = int(t), int(s)
                    results_data.append({
                        'variable': var,
                        'fitness': fitness,
                        'shape': s,
                        'transform': t
                    })

            # choose best parameter values, favouring lowest transformation
            df = pd.DataFrame(results_data)
            for var in self.resistance_network.variables:
                var_df = df[df['variable'] == var]
                best = var_df.loc[var_df['fitness'] == var_df['fitness'].max()]
                best = best.sort_values(by=['shape', 'transform']).iloc[0]
                best_params[var] = {
                    'transform': best['transform'],
                    'shape': best['shape']
                }

            if out:
                df.to_csv(
                    str(out)+".univariateFitness.tsv", index=False, sep="\t")

                # optional plots
                if plot:
                    # Define the PDF file path
                    pdf_path = str(out) + ".univariateFitness.pdf"
                    with PdfPages(pdf_path) as pdf:
                        for var in self.resistance_network.variables:
                            # Filter data for the current variable
                            var_data = df[df['variable'] == var]
                            # Create a pivot table for the heatmap
                            pivot_table = var_data.pivot(
                                index="shape",
                                columns="transform",
                                values="fitness"
                            )

                            fig, ax = plt.subplots(figsize=(10, 8))
                            _ = sns.heatmap(
                                pivot_table, ax=ax, annot=True, fmt=".1f",
                                cmap='viridis')
                            plt.title(f'{var}')
                            plt.xlabel('Transformation')
                            plt.ylabel('Shape')

                            # Highlight the best parameter combination
                            best_transform = best_params[var]['transform']
                            best_shape = best_params[var]['shape']
                            transform_pos = pivot_table.columns.tolist().index(
                                best_transform)
                            shape_pos = pivot_table.index.tolist().index(
                                best_shape)
                            rect = patches.Rectangle(
                                (transform_pos, shape_pos), 1, 1, linewidth=2,
                                edgecolor='red', facecolor='none')
                            ax.add_patch(rect)

                            pdf.savefig(fig)
                            plt.close(fig)

            self.fixed_params = best_params
            return best_params

        finally:
            # Terminate processes
            self.terminate_workers()
            self.seed = random.randint(1, 10000000)


class ModelRunnerTPE(ModelRunner):
    """
    Class to handle running TPE optimization for a ResistNet model.

    Attributes:
        seed (int): Seed for random number generator.
        resistance_network (ResistanceNetwork): An instance of
                                                ResistanceNetwork.
        verbose (bool): Flag to control verbosity of output.
        task_queue (Queue): Queue for tasks.
        result_queue (Queue): Queue for results.
        workers (list): List of worker processes.
        bests (HallOfFame): Hall of fame for best models.
        Various other parameters for model configuration.
    """

    def __init__(self, resistance_network, seed=1234, verbose=True):
        """
        Initializes a ModelRunner with a given resistance network, seed, and
        verbosity.

        Args:
            resistance_network (ResistanceNetwork or subclass): The resistance
                        network to optimize.
            seed (int): Seed for random number generator.
            verbose (bool): Flag to control verbosity of output.
        """
        super().__init__(resistance_network, seed, verbose)

        self.max_evals = 100
        self.num_workers = 10
        self.space = None  # This will be defined later

    def initialize_space(self):
        """Define the search space for hyperparameters."""
        self.space = {}
        for var_name in self.resistance_network.variables:
            # Fixed parameters (e.g., from the grid search) only constrain
            # the features they provide; the rest are still optimised.
            # NOTE: hp.uniform requires low < high, so fixed values use a
            # single-option hp.choice
            fixed = {}
            if self.fixed_params and var_name in self.fixed_params:
                fixed = {
                    k: v for k, v in self.fixed_params[var_name].items()
                    if pd.notna(v)
                }

            if 'sel' in fixed:
                self.space[f"{var_name}_sel"] = hp.choice(
                    f"{var_name}_sel",
                    [fixed['sel']]
                )
            else:
                self.space[f"{var_name}_sel"] = hp.choice(
                    f"{var_name}_sel",
                    [0, 1]
                )

            if 'weight' in fixed:
                self.space[f"{var_name}_weight"] = hp.choice(
                    f"{var_name}_weight",
                    [fixed['weight']]
                )
            elif self.fixWeight:
                self.space[f"{var_name}_weight"] = hp.choice(
                    f"{var_name}_weight",
                    [1.0]
                )
            elif self.min_weight:
                self.space[f"{var_name}_weight"] = hp.uniform(
                    f"{var_name}_weight",
                    self.min_weight,
                    1.0
                )
            else:
                self.space[f"{var_name}_weight"] = hp.uniform(
                    f"{var_name}_weight",
                    0.0,
                    1.0
                )

            if 'transform' in fixed:
                self.space[f"{var_name}_transform"] = hp.choice(
                    f"{var_name}_transform",
                    [fixed['transform']]
                )
            elif not self.fixShape:
                self.space[f"{var_name}_transform"] = hp.choice(
                    f"{var_name}_transform",
                    list(self.transforms) if self.transforms
                    else list(range(0, 9))
                )
            else:
                self.space[f"{var_name}_transform"] = hp.choice(
                    f"{var_name}_transform",
                    [0]
                )

            if 'shape' in fixed:
                self.space[f"{var_name}_shape"] = hp.choice(
                    f"{var_name}_shape",
                    [fixed['shape']]
                )
            elif not self.fixShape:
                # Log-uniform: on the 0-10 scale, small shapes give the
                # most different curves (large ones are all close to
                # linear), so they are drawn more often
                self.space[f"{var_name}_shape"] = hp.qloguniform(
                    f"{var_name}_shape",
                    0.0,
                    np.log(max(float(self.max_shape), 1.0)),
                    1.0
                )
            else:
                self.space[f"{var_name}_shape"] = hp.choice(
                    f"{var_name}_shape",
                    [0]
                )

            # Directional effect (SAMC only): 1 = moving towards higher
            # (transformed) values is harder, 0 = symmetric; the reversed
            # transformations give the opposite direction. Not where
            # variables can't be directional (directional False: the
            # coalescent model, whose only direction is the flow term)
            if self.num_attributes == 5:
                directional = getattr(self.resistance_network,
                                      "directional", True)
                self.space[f"{var_name}_asym"] = hp.choice(
                    f"{var_name}_asym",
                    [0] if self.fixAsym or not directional else [0, 1]
                )

        if self.per_km:
            # Maximum resistance per km K (standard model),
            # log-uniform from 1 (distance alone), as SAMC's
            net = self.resistance_network
            if net.fix_resist is not None:
                self.space["max_resistance"] = hp.choice(
                    "max_resistance", [float(net.fix_resist)]
                )
            else:
                self.space["max_resistance"] = hp.loguniform(
                    "max_resistance", 0.0, np.log(net.max_resist)
                )

        if self.num_attributes == 5:
            # Maximum resistance per km (SAMC)
            net = self.resistance_network
            if net.fix_resist is not None:
                self.space["max_resistance"] = hp.choice(
                    "max_resistance", [float(net.fix_resist)]
                )
            else:
                self.space["max_resistance"] = hp.loguniform(
                    "max_resistance", 0.0, np.log(net.max_resist)
                )
            # Flow term (SAMC only): direction (1 = moving upstream is
            # harder, -1 = easier, 0 = no flow term) and rate per km
            self.space["flow_dir"] = hp.choice(
                "flow_dir", [0] if self.fixFlow else [-1, 0, 1]
            )
            self.space["flow_rate"] = hp.loguniform(
                "flow_rate", np.log(MIN_FLOW), np.log(net.max_flow)
            )

    def set_tpe_parameters(self, max_evals=100, num_workers=10,
                           fitmetric="aic", fixWeight=None,
                           fixShape=None, fixAsym=False, min_weight=None,
                           max_shape=None, only_keep=None,
                           use_full=False, verbose=True, report_all=False,
                           awsum=0.95, fixed_params=None, out=None,
                           fixFlow=False, transforms=None):
        """
        Sets the TPE optimization parameters.

        Args:
            max_evals (int): Maximum number of evaluations.
            num_workers (int): Number of worker processes.
            fitmetric (str): Fitness metric to be used.
            fixWeight (bool): Constrain parameter weights to 1.0
            fixShape (bool): Turn off feature transformation.
            fixAsym (bool): Constrain asymmetry to 0.
            min_weight (float): Minimum allowable weight.
            max_shape (float): Maximum shape value.
            only_keep (bool): Only retain models where column "keep"=True.
            use_full (bool): Flag to use full dataset.
            verbose (bool): Flag to control verbosity of output.
            report_all (bool): Flag to generate full outputs for all models.
            awsum (float): Cumulative Akaike weight threshold to retain models.
            fixed_params (dict): Fixed parameters to narrow the search space.
            fixFlow (bool): Leave out the flow term (SAMC only).
            transforms (sequence or None): Transformation codes searched
                (default all, 0-8; e.g. params.MONOTONE).
        """
        self.max_evals = max_evals
        self.num_workers = num_workers
        self.fitmetric = fitmetric
        self.fixWeight = fixWeight
        self.fixShape = fixShape
        self.fixAsym = fixAsym
        self.fixFlow = fixFlow
        self.transforms = tuple(transforms) if transforms else None
        self.min_weight = min_weight
        self.max_shape = max_shape
        self.only_keep = only_keep
        self.use_full = use_full
        self.verbose = verbose
        self.report_all = report_all
        self.awsum = awsum
        # Keep fixed params set earlier (e.g., by optimise_univariate)
        if fixed_params is not None:
            self.fixed_params = fixed_params
        self.out = out

    def run_tpe(self, max_evals=100, threads=4, fitmetric="aic",
                fixWeight=None, fixShape=None, fixAsym=False, min_weight=None,
                max_shape=None, only_keep=None,
                use_full=False, verbose=True, report_all=False, nFail=None,
                awsum=0.95, fixed_params=None, out=None, plot=True, reps=10,
                n_startup=40, n_candidates=48, gamma=0.15, pweight=0.7,
                fixFlow=False, transforms=None):
        """
        Runs the TPE optimization for optimizing the ResistNet model.

        Args:
            max_evals (int): Maximum number of iterations; each iteration
                             evaluates one model per chain.
            threads (int): Number of worker processes.
            fitmetric (str): Fitness metric to be used.
            fixWeight (bool): Constrain parameter weights to 1.0.
            fixShape (bool): Turn off feature transformation.
            fixAsym (bool): Constrain asymmetry to 0.
            min_weight (float): Minimum allowable weight.
            max_shape (float): Maximum shape value.
            only_keep (bool): Only retain models where column "keep"=True.
            use_full (bool): Flag to use full dataset.
            verbose (bool): Flag to control verbosity of output.
            report_all (bool): Flag to generate full outputs for all retained
                               models.
            nFail (int, optional): Stop after this many iterations without
                         improving the best model, counted after the
                         n_startup random start-up iterations. None
                         (default): run all max_evals iterations.
            awsum (float): Cumulative Akaike weight threshold to retain top N
                           models.
            fixed_params (dict): Fixed parameters to narrow the search space.
            reps (int): Number of independent TPE chains; the best model from
                        each is retained in the Hall of Fame.
            fixFlow (bool): Leave out the flow term (SAMC only).
            transforms (sequence or None): Transformation codes searched
                (default all, 0-8).
        """
        try:
            # Set TPE parameters
            self.set_tpe_parameters(max_evals, threads, fitmetric, fixWeight,
                                    fixShape, fixAsym, min_weight, max_shape,
                                    only_keep, use_full, verbose,
                                    report_all, awsum, fixed_params, out,
                                    fixFlow, transforms)

            # Parse optional input fixed_params
            if fixed_params:
                self.parse_fixed_params(fixed_params)

            # Write fixed params if provided
            if out and self.fixed_params:
                self.write_fixed_params(str(out) + ".fixedParams.tsv")

            # Define the search space
            self.initialize_space()

            # Create the domain for hyperopt
            domain = Domain(dummy_objective, self.space)

            # Initialize one Trials object per independent chain; the chains'
            # evaluations are shared among the worker processes
            trials_list = [Trials() for _ in range(reps)]

            # Start workers
            self.start_workers(threads)

            best_loss = float('inf')
            global_fails = 0

            for iteration in range(max_evals):
                # Check if the global failure threshold has been reached
                if nFail is not None and global_fails >= nFail:
                    print(f"Stopping due to {nFail} consecutive failures")
                    break

                param_sets = []
                for trials in trials_list:
                    new_ids = trials.new_trial_ids(1)
                    seed = random.randint(1, 1000000000)
                    param_set = tpe.suggest(new_ids,
                                            domain,
                                            trials,
                                            seed,
                                            prior_weight=pweight,
                                            n_startup_jobs=n_startup,
                                            n_EI_candidates=n_candidates,
                                            gamma=gamma)
                    param_sets.append(param_set[0])

                inds = {}

                # Convert and submit parameter sets to the task queue
                for idx, params in enumerate(param_sets):
                    individual = self.convert_params_to_individual(params)
                    inds[idx] = individual
                    self.task_queue.put(('evaluate', idx, individual))

                # Retrieve results from the result queue
                results = []
                for idx, params in enumerate(param_sets):
                    result_id, fitness, res = self.result_queue.get()
                    results.append((result_id, fitness, res))

                # Track if the global best loss has improved
                global_improved = False

                # Process results and update Trials objects
                for result_id, fitness, res in results:
                    trial = trials_list[result_id]
                    trial.insert_trial_doc({
                        'state': 2,  # This indicates the trial has finished
                        'tid': len(trial.trials),
                        'spec': None,
                        'result': {
                            'loss': -fitness,
                            'status': 'ok',
                            'res': res
                        },
                        'misc': {
                            'tid': len(trial.trials),
                            'cmd': 'domain_attachment',
                            'idxs': param_sets[result_id]['misc']['idxs'],
                            'vals': param_sets[result_id]['misc']['vals'],
                        },
                        'exp_key': None,
                        'owner': None,
                        'version': 0,
                        'book_time': None,
                        'refresh_time': None,
                    })
                    trial.refresh()

                    if -fitness < best_loss:
                        best_loss = -fitness
                        global_improved = True

                # Update fails count (the start-up iterations are random, so
                # only count the TPE iterations after them)
                if global_improved:
                    global_fails = 0
                elif iteration >= n_startup:
                    global_fails += 1

                if verbose:
                    print(
                        f"Iteration {iteration+1}, Current Best: {best_loss}"
                    )

            if verbose:
                for i, trials in enumerate(trials_list):
                    i_best = trials.best_trial['result']['loss']
                    print(f"Chain {i + 1}: Best = {i_best}")

            # Process Hall of Fame to select the best model from each replicate
            self.process_hall_of_fame(trials_list)

            # Output results
            self.run_output(out, verbose, plot)

        finally:
            # Terminate worker processes
            self.terminate_workers()

    def convert_params_to_individual(self, params):
        """
        Converts the hyperparameter dictionary to the correct format for
        evaluation.

        Args:
            params (dict): Hyperparameters for the model.

        Returns:
            list: Formatted individual list.
        """
        num_attributes = self.num_attributes
        num_vars = len(self.resistance_network.variables)
        individual = [0] * (num_vars * num_attributes)

        # extract parameter settings; misc.vals holds the option index for
        # hp.choice, so map back to the actual values
        vals = {k: v[0] for k, v in params["misc"]["vals"].items()}
        model = space_eval(self.space, vals)

        for var_index, var_name in enumerate(
            self.resistance_network.variables
        ):
            idx_base = var_index * num_attributes
            individual[idx_base] = int(model[f"{var_name}_sel"])
            individual[idx_base + 1] = float(model[f"{var_name}_weight"])
            individual[idx_base + 2] = int(model[f"{var_name}_transform"])
            individual[idx_base + 3] = int(
                round(model[f"{var_name}_shape"])
                )
            if num_attributes == 5:
                individual[idx_base + 4] = int(model[f"{var_name}_asym"])
        if num_attributes == 5:
            individual.append(float(model["max_resistance"]))
            individual.append(
                float(model["flow_dir"]) * float(model["flow_rate"]))
        elif self.per_km:
            individual.append(float(model["max_resistance"]))
        return individual

    def process_hall_of_fame(self, trials_list):
        """
        Processes the Hall of Fame to select the best model from each replicate

        Args:
            trials_list (list): List of Trials objects, one for each replicate.
        """
        try:
            best_models = []
            for i, trials in enumerate(trials_list):
                if trials.trials:
                    # Extract the best trial
                    best_trial = min(
                        trials.trials,
                        key=lambda trial: trial['result']['loss']
                    )
                    individual = self.convert_params_to_individual(best_trial)
                    fitness = -best_trial['result']['loss']
                    # -inf: no variables selected, or evaluation failed
                    if fitness == float('-inf'):
                        continue
                    # res is None if the evaluation failed
                    res = best_trial['result'].get('res') or [np.nan] * 4
                    best_model = [fitness] + individual + res
                    best_models.append(best_model)

            if not best_models:
                raise ValueError(
                    "No valid models found (all had fitness -inf); try "
                    "increasing the number of iterations"
                )

            # Define the column names based on the provided example structure
            num_vars = len(self.resistance_network.variables)
            num_attributes = self.num_attributes
            individual_columns = [""] * (num_vars * num_attributes)
            for var_index, var_name in enumerate(
                self.resistance_network.variables
            ):
                idx_base = var_index * num_attributes
                individual_columns[idx_base] = f"{var_name}"
                individual_columns[idx_base + 1] = f"{var_name}_weight"
                individual_columns[idx_base + 2] = f"{var_name}_trans"
                individual_columns[idx_base + 3] = f"{var_name}_shape"
                if num_attributes == 5:
                    individual_columns[idx_base + 4] = f"{var_name}_asym"

            if num_attributes == 5:
                individual_columns.extend(["max_resistance", "flow"])
            elif self.per_km:
                individual_columns.append("max_resistance")
            res_columns = ['loglik', 'r2m', 'aic', 'delta_aic_null']
            columns = ['fitness'] + individual_columns + res_columns

            # Create DataFrame from the list of best models
            df = pd.DataFrame(best_models, columns=columns)

            # Create the Hall of Fame
            self.bests = HallOfFame.from_dataframe(df)

        except Exception as e:
            print(f"An error occurred while processing the Hall of Fame: {e}")
            raise


def dummy_objective(params):
    return 0
