#!/usr/bin/env python3
import os
import random
from datetime import datetime

from resistnet.params import parseArgs
from resistnet.resistance_network import ResistanceNetwork
from resistnet.samc_network import ResistanceNetworkSAMC
from resistnet.coalescent_network import ResistanceNetworkCoalescent
from resistnet.model_optimisation import ModelRunnerTPE
from resistnet.compare import write_comparison
from resistnet.report import build_report
from resistnet.utils import vcf_distances


def main():
    """
    Main function to run the ResistNet application.
    """
    # Step 0: Read command-line arguments
    params = parseArgs()

    # Seed random number generator
    if not params.seed:
        params.seed = int(datetime.now().timestamp())
    random.seed(params.seed)

    # Each model's outputs go to {out}/{model}/{name}.*, where name is the
    # last part of --out
    name = os.path.basename(os.path.normpath(params.out))

    # Genetic distances from a VCF, with autoStreamTree
    if params.vcf:
        os.makedirs(params.out, exist_ok=True)
        print(f"Computing genetic distances ({params.gendist}) among the "
              f"sites from {params.vcf} with autoStreamTree")
        params.inmat = vcf_distances(
            params.vcf, params.popmap, params.coords,
            os.path.join(params.out, name), dist=params.gendist,
            concat=params.concat)
        print(f"Genetic distances written to {params.inmat}\n")

    runs = {}
    for model in params.models:
        prefix = os.path.join(params.out, model, name)
        os.makedirs(os.path.dirname(prefix), exist_ok=True)
        if len(params.models) > 1:
            print(f"\n=== Fitting the {model} model ===\n")
        if model == "resistance":
            if params.fix_resist is not None:
                print("Standard model: resistance per km, from 1 to "
                      f"{params.fix_resist:g} (--fix_resist)")
            else:
                print("Standard model: resistance per km, from 1 to a "
                      "maximum optimised up to "
                      f"{params.max_resist:g}")

        # Step 1: Initialise network
        network = build_network(params, model, prefix)

        # The coalescent density, a hyperparameter: optionally pre-fitted
        # here, then fixed in the search
        if model == "coalescent" and params.coal_prefit:
            network.prefit_density(*params.coal_density_range, oname=prefix)

        # write new output geodatabase
        if params.shapefile:
            network.write_geodataframe(prefix, params.output_driver)

        runner = ModelRunnerTPE(
            resistance_network=network,
            seed=params.seed,
            verbose=True
        )

        # Optionally optimise transformations for each parameter
        if params.gridSearch:
            runner.optimise_univariate(
                fitmetric=params.fitmetric,
                threads=params.procs,
                max_shape=params.max_shape,
                out=prefix,
                plot=True,
                verbose=True
            )

        # Step 2: Run optimisation
        runner.run_tpe(
            max_evals=params.max_iter,
            fitmetric=params.fitmetric,
            threads=params.procs,
            nFail=params.nfail,
            fixWeight=params.fixWeight,
            fixShape=params.fixShape,
            fixAsym=params.fixAsym,
            fixFlow=params.fixFlow,
            min_weight=params.min_weight,
            max_shape=params.max_shape,
            awsum=params.awsum,
            only_keep=True,
            use_full=params.use_full,
            report_all=params.report_all,
            fixed_params=params.transFile,
            out=prefix,
            plot=True,
            verbose=True,
            pweight=params.pweight,
            reps=params.reps,
            n_startup=params.nstart,
            n_candidates=params.ncand,
            gamma=params.gamma
        )
        # Step 2b: resistance model: stepwise variable selection under the
        # network likelihood, from the TPE search's best model and from
        # distance alone
        if model == "resistance" and params.likelihood != "mlpe":
            from resistnet.stepwise import run_selection
            print(f"\nSelecting variables (likelihood {params.likelihood}, "
                  f"threshold {params.select_thr:g})\n")
            run_selection(network, prefix, likelihood=params.likelihood,
                          thr=params.select_thr, sim_loci=params.sim_loci,
                          components=locus_components(params),
                          seed=params.seed, procs=params.procs,
                          verbose=True)
        runs[model] = (network, runner, prefix)

    # Step 3: With both models, rank their models together
    if len(runs) > 1 and params.inmat:
        write_comparison(runs, os.path.join(params.out, name))

    # Step 4: Interactive report of the run (of the standard and SAMC
    # models; the coalescent model's outputs are not in it yet)
    if any(m in runs for m in ("resistance", "samc")):
        build_report(params.out)


def locus_components(params):
    """Per-locus FST terms for --likelihood locus: autoStreamTree's
    --locus_components output, or computed from --vcf (with the same
    --concat); None for the other likelihoods"""
    if params.likelihood != "locus":
        return None
    from resistnet.noise_cov import read_components, vcf_components
    if params.locus_components:
        return read_components(params.locus_components)
    print(f"Computing per-locus FST terms from {params.vcf} with "
          "autoStreamTree")
    return vcf_components(params.vcf, params.popmap, params.coords,
                          concat=params.concat)


def build_network(params, model, prefix):
    """
    Builds the network for a model ("resistance", "samc" or "coalescent").
    """
    if model == "coalescent":
        return ResistanceNetworkCoalescent(
            network=params.network,
            shapefile=params.shapefile,
            sizes=params.sizes,
            coords=params.coords,
            variables=params.variables,
            agg_opts=params.agg_opts,
            inmat=params.inmat,
            reachid_col=params.reachid_col,
            length_col=params.length_col,
            infer_origin=params.infer_origin,
            ne=params.ne,
            max_resist=params.max_resist,
            fix_resist=params.fix_resist,
            max_flow=params.max_flow,
            cell_km=params.coal_cell_km,
            density=params.coal_density,
            out=prefix,
            verbose=True
        )
    if model == "samc":
        return ResistanceNetworkSAMC(
            network=params.network,
            shapefile=params.shapefile,
            sizes=params.sizes,
            coords=params.coords,
            variables=params.variables,
            agg_opts=params.agg_opts,
            inmat=params.inmat,
            reachid_col=params.reachid_col,
            length_col=params.length_col,
            infer_origin=params.infer_origin,
            ne=params.ne,
            max_resist=params.max_resist,
            fix_resist=params.fix_resist,
            max_flow=params.max_flow,
            cell_km=params.cell_km,
            absorption=params.samc_absorption,
            pairs=params.samc_pairs,
            out=prefix,
            verbose=True
        )
    return ResistanceNetwork(
        network=params.network,
        shapefile=params.shapefile,
        coords=params.coords,
        variables=params.variables,
        agg_opts=params.agg_opts,
        inmat=params.inmat,
        reachid_col=params.reachid_col,
        length_col=params.length_col,
        out=prefix,
        verbose=True,
        max_resist=params.max_resist,
        fix_resist=params.fix_resist
    )


# Call main function
if __name__ == '__main__':
    os.environ['USE_PYGEOS'] = '0'
    main()
