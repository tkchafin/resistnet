# ResistNet

`ResistNet` is a Python program for optimising environmental resistance models in dendritic spatial networks, such as riverscapes. It includes utilities for optimising models from an arbitrary number of environmental covariates using Bayesian optimisation (Tree-structured Parzen Estimators; TPE), simulating datasets (e.g., for power analyses), and model-averaging results within runs or across replicates.

## Table of Contents:
1. [Installation](#install)
    1. [Installing from GitHub](#install_dev)
2. [Usage](#usage)
    1. [Command-line Interface](#usage_cli)
    2. [Input Files](#inputs)
    3. [Outputs](#outputs)
    4. [Optimisation Parameters](#opt_params)
    5. [The Standard Model](#standard)
    6. [Variable Selection Under the Network Likelihood](#selection)
    7. [Directional Models (SAMC)](#samc)
    8. [The Coalescent Model](#coalescent)
    9. [Interactive Report](#html_report)
    10. [Comparing the Two Models](#compare)
3. [Tutorials](#tutorials)
    1. [Example Dataset](#example)
    2. [Utility Scripts](#scripts)
    3. [Integrating into workflows](#workflows)
4. [Contributing](#contrib)
    1. [Reporting Issues](#report)
    2. [Making Changes](#changes)
    3. [Unit Tests and CI](#testci)

## Installation <a name="install"></a>

The simplest way to install the most recent release is using conda/mamba.

With a conda installation, first create a new environment, and activate it:
```
conda create -n resistnet python=3.10
conda activate resistnet
```

Then, install resistnet (note I use mamba here, but conda will work as well):
```
mamba install -c conda-forge -c bioconda -c ecoevoinfo resistnet
```

### Installation from GitHub

To instead install the development version on GitHub, you first need to clone the repository:

```
git clone https://github.com/tkchafin/resistnet.git
cd resistnet
```

Then, you can use the `environment.yml` file to install the dependencies via conda or mamba, and then activate the environment:

```
mamba env create -f environment.yml
mamba activate resistnet
```

Then you can install `resistnet` using pip:
```
pip install -e .
```

## Usage <a name="usage"></a>

### Command-line Interface <a name="usage_cli"></a>

The core `ResistNet` functionality is accessed via the `runResistnet.py` script. This can be found in the `scripts/` directory (if cloning the repository from GitHub), or wherever your binaries are installed (if installed via conda/ pip).

All executables bundled in `ResistNet` have a help menu which can be displayed by calling them with `-h`. To view the help menu for `runResistnet.py`, simply enter:

```
runResistnet.py -h
```

This will show the currently available options:

```
usage: runResistnet.py [-h] [-g INMAT] [-s SHAPEFILE] [-c COORDS] [-n NETWORK]
                       [--vcf VCF] [--popmap POPMAP]
                       [--gendist {LINFST,FST,JOST,HARMD,CHORD,PDIST}]
                       [--concat {none,loc,all}]
                       [--max_missing_ind MAX_MISSING_IND]
                       [--max_missing_locus MAX_MISSING_LOCUS]
                       [--max_missing_pop MAX_MISSING_POP] [--min_mac MIN_MAC]
                       [--min_maf MIN_MAF] [--no_filter] [--seed SEED]
                       [--reachid_col REACHID_COL] [--length_col LENGTH_COL]
                       [-t PROCS] [-o OUT] [-O {SHP,GPKG,GDB}] [--gridSearch]
                       [--transFile TRANSFILE] [-v VARS] [-V VARFILE]
                       [-F NFAIL] [-i MAX_ITER] [-r REPS] [-P PWEIGHT]
                       [-S NSTART] [-C NCAND] [-G GAMMA]
                       [-f {aic,loglik,r2m,delta}] [--fixWeight] [--fixShape]
                       [--max_shape MAX_SHAPE] [--min_weight MIN_WEIGHT]
                       [--transforms TRANSFORMS]
                       [--likelihood {locus,reach,mlpe}] [--no_hump_rerun]
                       [--select_thr SELECT_THR]
                       [--locus_components LOCUS_COMPONENTS]
                       [--model {resistance,samc,coalescent,all,both}]
                       [--samc] [--sizes SIZES] [--ne NE]
                       [--infer_origin INFER_ORIGIN] [--max_resist MAX_RESIST]
                       [--fix_resist FIX_RESIST] [--fixAsym]
                       [--max_flow MAX_FLOW] [--fixFlow]
                       [--samc_absorption {none,sites}]
                       [--samc_pairs {max,mean}] [--coal_cell_km COAL_CELL_KM]
                       [--coal_density COAL_DENSITY] [--coal_prefit]
                       [--coal_density_range LO HI] [--cell_km CELL_KM]
                       [-a AWSUM] [--use_full] [--report_all]

Optimise resistance networks using Tree-structured Parzen Estimators (TPE)

options:
  -h, --help            show this help message and exit
  -g, --inmat INMAT     Input distance matrix (usually genetic distances)
                        (default: None)
  -s, --shapefile SHAPEFILE
                        Path to shapefile, geodatabase, or GPKG file (default:
                        None)
  -c, --coords COORDS   Input tsv containing sample coordinates (default:
                        None)
  -n, --network NETWORK
                        Pre-formatted pickled network file (default: None)
  --vcf VCF             VCF of the individuals, to compute the genetic
                        distances among sites with autoStreamTree (instead of
                        -g; needs --popmap) (default: None)
  --popmap POPMAP       With --vcf: tsv of individual and site (the site
                        labels of -c) on each line (default: None)
  --gendist {LINFST,FST,JOST,HARMD,CHORD,PDIST}
                        With --vcf: genetic distance (autoStreamTree's
                        -d/--dist): LINFST = FST / (1 - FST), FST (Weir &
                        Cockerham's theta), JOST (Jost's D), HARMD (harmonic
                        mean of Jost's D over loci), CHORD (Cavalli-Sforza &
                        Edwards), PDIST (mean p-distance between individuals)
                        (default: LINFST)
  --concat {none,loc,all}
                        With --vcf: combine SNPs (autoStreamTree's
                        -C/--concat): none (each SNP a locus), loc (the SNPs
                        of each CHROM joined into one locus, e.g. RAD loci),
                        or all (default: none)
  --max_missing_ind MAX_MISSING_IND
                        With --vcf: drop individuals missing more than this
                        proportion of the SNPs (1: off) (default: 0.9)
  --max_missing_locus MAX_MISSING_LOCUS
                        With --vcf: drop SNPs missing in more than this
                        proportion of the individuals (1: off) (default: 0.8)
  --max_missing_pop MAX_MISSING_POP
                        With --vcf: drop SNPs missing in more than this
                        proportion of the individuals of any site (1: off)
                        (default: 1.0)
  --min_mac MIN_MAC     With --vcf: drop SNPs with a minor allele count below
                        this (2: singletons; 0: off) (default: 2)
  --min_maf MIN_MAF     With --vcf: drop SNPs with a minor allele frequency
                        below this (0: off; filtering that discards data costs
                        power, see README) (default: 0.0)
  --no_filter           With --vcf: use the VCF as it is (no SNPio filtering)
                        (default: False)
  --seed SEED           Random number seed (default: None)
  --reachid_col REACHID_COL
                        Reach ID in geodatabase (default: HYRIV_ID)
  --length_col LENGTH_COL
                        Length attribute in geodatabase (default: LENGTH_KM)
  -t, --procs PROCS     Number of parallel processors (default: 1)
  -o, --out OUT         Output directory and prefix: -o DIR/NAME writes each
                        model's outputs to DIR/NAME/{model}/NAME.* (and, with
                        --model all or both, the comparison to
                        DIR/NAME/NAME.*) (default: output)
  -O, --output_driver {SHP,GPKG,GDB}
                        Output driver for annotated geodataframe (default:
                        GPKG)
  --gridSearch          Run grid-search to find fixed transformations
                        (default: False)
  --transFile TRANSFILE
                        Read fixed transformations from file (default: None)
  -v, --vars VARS       Comma-separated list of variables to use (default:
                        None)
  -V, --varfile VARFILE
                        Optional file with variables provided as: var \t
                        <Optional aggregator function> (default: None)
  -F, --nfail NFAIL     Number of iterations without improvement to stop
                        (counted after the --nstart random start-up
                        iterations). Default: off (run all --max_iter
                        iterations) (default: None)
  -i, --max_iter MAX_ITER
                        Maximum number of iterations (one model per chain
                        each) (default: 2000)
  -r, --reps REPS       Number of independent TPE chains (default: 10)
  -P, --pweight PWEIGHT
                        TPE prior weight (default: 0.7)
  -S, --nstart NSTART   Initial random evaluations per chain (default: 20)
  -C, --ncand NCAND     TPE expected improvement candidate points (default:
                        48)
  -G, --gamma GAMMA     TPE gamma (0-1; fraction of trials treated as "good")
                        (default: 0.15)
  -f, --fitmetric {aic,loglik,r2m,delta}
                        Fitness metric used to evaluate models (delta = change
                        in AIC relative to the null model) (default: aic)
  --fixWeight           Fix all variable weights at 1.0 (default: False)
  --fixShape            Turn off variable transformations (default: False)
  --max_shape MAX_SHAPE
                        Maximum shape parameter (shapes from 1 are searched
                        log-uniformly) (default: 15)
  --min_weight MIN_WEIGHT
                        Minimum weight parameter (default: 0.0)
  --transforms TRANSFORMS
                        Transformations searched (TPE search, --gridSearch and
                        the stepwise selection): monotone (none and the four
                        monomolecular forms, as ResistanceGA's default
                        select.trans "M"; no Ricker humps), all (none and the
                        eight Ricker and monomolecular forms, as
                        ResistanceGA's "A"), or a comma-separated list of
                        codes 0-8 (see the Hall of Fame) (default: monotone)
  --likelihood {locus,reach,mlpe}
                        Resistance model: after the TPE search (scored by
                        MLPE, as ResistanceGA), select the model's variables
                        stepwise under a likelihood with the noise structure
                        of a river network (pairs whose paths share reaches
                        share their drift): locus (the noise covariance of the
                        pairwise distances, measured from the per-locus data:
                        --vcf or --locus_components; the default when they are
                        given), reach (MLPE + reach effect only; the default
                        with a distance matrix alone), or mlpe (no selection:
                        the TPE search's models only, as ResistanceGA)
                        (default: None)
  --no_hump_rerun       Without the Ricker family (e.g. --transforms
                        monotone), the selection is followed by a hump check,
                        and where a humped form of a variable gains at least
                        --select_thr the selection is rerun with the Ricker
                        family added; this turns the rerun off (the check is
                        still reported) (default: False)
  --select_thr SELECT_THR
                        AIC threshold per variable in the stepwise selection:
                        a variable must improve the AIC by this much to enter
                        and cost this much to leave (default: 6.0)
  --locus_components LOCUS_COMPONENTS
                        --likelihood locus: autoStreamTree's per-locus FST
                        terms (<out>.locusComponents.npz from autoStreamTree
                        --locus_components) (default: None)
  --model {resistance,samc,coalescent,all,both}
                        Model to fit: resistance (sums of reach resistances
                        along the paths between sites; default), samc (spatial
                        absorbing Markov chain: conditional first passage
                        times among sites, allowing directional effects),
                        coalescent (Lundgren & Ralph's mean coalescence times
                        among sites, allowing directional effects), all (the
                        three, fitted separately, then ranked together by
                        AIC), or both (resistance and samc, fitted separately,
                        then ranked together) (default: None)
  --samc                Same as --model samc (default: False)
  --sizes SIZES         SAMC: tsv with columns sample, size (effective
                        population sizes; absorption at each site is 1/(2 *
                        size)) (default: None)
  --ne NE               SAMC: effective population size of every site, if no
                        --sizes (default: 100)
  --infer_origin INFER_ORIGIN
                        SAMC: attribute giving the next downstream reach ID
                        (default: NEXT_DOWN)
  --max_resist MAX_RESIST
                        Upper limit for the maximum resistance per km
                        (relative to a minimum of 1), which is optimised (as
                        ResistanceGA's max.cont) (default: 1000.0)
  --fix_resist FIX_RESIST
                        Fix the maximum resistance instead of optimising it
                        (default: None)
  --fixAsym             SAMC: do not consider directional effects of variables
                        (the flow term can still be directional; see
                        --fixFlow) (default: False)
  --max_flow MAX_FLOW   SAMC and coalescent: upper limit for the rate of the
                        flow (upstream vs downstream) term, per km; also
                        scales SAMC directional strengths. Default: 15 / the
                        network's span (km from the outlet to the furthest
                        node), so that 2 x rate x span <= 30 (default: None)
  --fixFlow             SAMC: leave out the flow (upstream vs downstream) term
                        (default: False)
  --samc_absorption {none,sites}
                        SAMC: no absorption (passage times are hitting times),
                        or absorption 1/(2 Ne) at each site per visit
                        (default: none)
  --samc_pairs {max,mean}
                        SAMC: how the passage times of the two directions
                        between two sites are combined (default: mean)
  --coal_cell_km COAL_CELL_KM
                        Coalescent model: distance between neighbouring points
                        of its lattice (km) (default: 5.0)
  --coal_density COAL_DENSITY
                        Coalescent model: population per km of river, setting
                        the coalescence rates relative to the movement rates
                        (default: 1000.0)
  --coal_prefit         Coalescent model: pre-fit the density before the
                        search (flow alone profiled over --coal_density_range;
                        the best is kept fixed in the search and counted as
                        one parameter); replaces --coal_density (default:
                        False)
  --coal_density_range LO HI
                        Coalescent model: density range of the pre-fit (per
                        km) (default: [10.0, 1000000.0])
  --cell_km CELL_KM     SAMC: distance between neighbouring states of the
                        lattice the walker moves on (km; samc's cell size).
                        Default: the network's shortest reach (its native
                        resolution), raised if needed to keep the lattice
                        within 20000 states (default: None)
  -a, --awsum AWSUM     Cumulative Akaike weight threshold (default: 1.0)
  --use_full            Use full rather than natural model averaging (default:
                        False)
  --report_all          Plot outputs for all retained models (default: False)
```

The use of these options are described below.

### Input Files <a name="inputs"></a>

#### Coordinates 

Coordinates for your populations or individuals should be provided as a tab-delimited table, using the `-c/ --coords` argument. An example can be found in `src/resistnet/data/nmt.pointCoords.txt`:
```
sample  lat     long
CCFE    38.37291666666618       -96.49375000000065
CCOT    38.38541666666615       -96.54791666666732
CESG    38.38124999999949       -96.164583333334
NAME    38.51041666666617       -96.30625000000067
NDUN    38.54374999999947       -96.34375000000068
...
...
```

The columns required are "sample", "lat", and "long", any other present columns will be ignored. Note that samples (or populations) defined here will require labelling which is consistent in the genetic distance matrix (described below). 

#### Genetic distance matrix 

The input genetic distance matrix, supplied via the `-g/ --inmat` argument, should be a tab-delimited file with both column and row names, matching the samples provided in the coordinates file. 

The example dataset comes with an input genetic distance matrix (pairwise linearised F<sub>ST</sub>, F<sub>ST</sub>/(1 - F<sub>ST</sub>)) for reference, at `src/resistnet/data/nmt.popGenDistMat.txt`:

```
        CCFE    CCOT    CESG    NAME    ...
CCFE    0.0     0.0059491931752027214   0.0038011061193934034   0.08831964633972295     ...
CCOT    0.0059491931752027214   0.0     0.021867693862724382    0.1290622519846013      ...
...
...
```

There are a number of packages available to generate this pairwise distance matrix; the example's was produced with [`autoStreamTree`](https://github.com/tkchafin/autostreamtree) (`-d LINFST -C loc`, Weir & Cockerham's F<sub>ST</sub> with the SNPs of each locus joined).

Alternatively, `ResistNet` can compute the matrix itself from a VCF of the individuals, with `autoStreamTree`'s genetic distances (the same as its `--run GENDIST` with a population map): give `--vcf` and `--popmap` (a tab-delimited file with an individual and its site on each line, using the site labels of `-c`) instead of `-g`. `--gendist` chooses the distance (`autoStreamTree`'s `-d`, default LINFST) and `--concat` how SNPs are combined (`autoStreamTree`'s `-C`: `none`, each SNP a locus; `loc`, the SNPs of each VCF CHROM joined into one locus, e.g. RAD loci; or `all`). Individuals of other sites, or missing from the VCF, are left out, and every site needs individuals in the VCF. The matrix is written to `DIR/NAME/NAME.popGenDistMat.txt` (for `-o DIR/NAME`), so later runs can use it with `-g`. The example's matrix is the same as `--vcf ... --popmap ... --concat loc` with the study's SNPs (not bundled).

#### Geodatabase

The input stream network can be provided as a shapefile, geodatabase, or GPKG file, all passed using the `-s/--shapefile` option. Alternatively, a network previously built by `ResistNet` or `autoStreamTree` (e.g., `$out.subgraph.net`) can be passed with `-n/--network`, which avoids re-building the network from the shapefile. There are a number of requirements for this file in order for the result to create a valid network. I highly recommend using the existing global stream datasets provided by the [HydroLab group](https://wp.geog.mcgill.ca/hydrolab/) at McGill University, specifically the [HydroAtlas](https://www.hydrosheds.org/page/hydroatlas) or [free-flowing rivers dataset](https://wp.geog.mcgill.ca/hydrolab/free-flowing-rivers/) as these are already properly formatted for use, and contain a large number of covariates as reach-level annotations which can be analysed by `ResistNet`. You will also need to provide the reach identifier `--reachid_col` (default is "HYRIV_ID") and reach length (`--length_col`) (default "LENGTH_KM"). 

If for some reason you cannot use the HydroRIVERS dataset, you will need to do some things first before loading your shapefile into autoStreamTree. First, you will need to include two variables in the attribute table of your shapefile: 1) a reach ID must provide a unique identifier to each stream reach; and 2) a reach length variable should give the length of each segment. Next, because sometime large stream layers will have small gaps in between streams, you will need to span any small gaps between streams which should be contiguous, and also dissolve any lines that overlap with one another so that any given section of river is represented by a single line. There are some scripts in a complementary package that can help with these steps using the ArcPy API: <https://github.com/stevemussmann/StreamTree_arcpy>.

Note that a valid path is required between all sites. Thus, if you are analyzing data from multiple drainages which only share an oceanic connection (or a connection which is otherwise absent from your dataset), you will need to augment the shapefile. For example this could be accomplished by adding a vector representing the coastline to create an artificial connection among drainages.


### Outputs <a name="outputs"></a>

After parsing all of the inputs, `ResistNet` runs `-r,--reps` independent TPE chains. In each iteration, every chain proposes one model parameterization (which variables are included, and their weights, transformations, and shapes), and these are evaluated in parallel by `-t,--procs` worker processes. Each model is fitted to the genetic distances with a maximum-likelihood population effects (MLPE) mixed model (Clarke et al. 2002, as implemented in [ResistanceGA](https://github.com/wpeterman/ResistanceGA)), and scored using the fitness metric chosen with `-f,--fitmetric` (by default AIC). The first `-S,--nstart` models in each chain are random; after that, TPE uses the previous evaluations to propose new models. After each iteration, the best result so far across all chains is printed to the terminal (stdout), as a loss to be minimised (for the default `-f aic` this is the AIC itself; for the other metrics it is their negative):
```
Standard model: resistance per km, from 1 to a maximum optimised up to 1000
Building network from shapefile: ./src/resistnet/data/nmt.gpkg
WARNING: This can take a while with very large files!
Read 14 points.


Extracting full subgraph...

Merging redundant paths...


Starting worker 0 with seed 1234
Starting worker 1 with seed 1235
Starting worker 2 with seed 1236
Starting worker 3 with seed 1237

Iteration 1, Current Best: -373.28673696921066
Iteration 2, Current Best: -378.79724054203325
Iteration 3, Current Best: -378.79724054203325
Iteration 4, Current Best: -378.79724054203325
...
...
```
The optimisation stops after `-i,--max_iter` iterations (default 2000), or earlier if `-F,--nfail` is given and the best result has not improved for that many consecutive iterations (not counting the `-S,--nstart` random start-up iterations, which explore the space before the search proper). The best model found by each chain is then reported:
```
...
...
Iteration 50, Current Best: -451.4939698069141
Chain 1: Best = -451.43103963132376
Chain 2: Best = -411.3533917455675
Chain 3: Best = -451.4939698069141
Chain 4: Best = -427.39680589186753
...
...
```

The best model from each chain is retained in the Hall of Fame, which is used for multi-model inference (Akaike weights, relative variable importance, and model-averaged weights and resistances). A series of plots and tables will then be produced in a directory for the model: with `-o DIR/NAME`, in `DIR/NAME/{model}/`, named `NAME.*`, where `{model}` is `resistance` or `samc` (see `--model`). For example, `-o results/nmt` writes `results/nmt/resistance/nmt.HallOfFame.tsv` and so on (below, `output.*`):

| File Name                                    | Description                                                                                                                     |
|----------------------------------------------|---------------------------------------------------------------------------------------------------------------------------------|
| output.minimalSubgraph.net                   | Compressed representation of the minimized subgraph                                                                             |
| output.HallOfFame.tsv                        | Full text specification of the retained models for the run                                                                      |
| output.bestModel.tsv                         | Weights, transformations, and shapes of the best model                                                                          |
| output.modelSpec.json                        | Each Hall of Fame model with the constants needed to apply it to another network (see `predictResistnet.py`)                    |
| output.ICprofile.pdf                         | AIC of the retained models                                                                                                      |
| output.minimalSubgraph.pdf                   | Graphical representation of the minimized subgraph                                                                              |
| output.modavgWeights.tsv                     | Table giving the model-averaged weights for each covariate                                                                      |
| output.Model-Average.PairwiseRegplot.pdf     | Regression of pairwise resistance X genetic distances                                                                           |
| output.pairPlot.pdf                          | Plots of pairwise correlation between fitness metrics across sampled models                                                     |
| output.Model-Average.ResistanceEdges.tsv     | Resistance of each reach by reach ID: per km, not multiplied by the reach's length                                                |
| output.pointsTable.txt                       | Table of points                                                                                                                 |
| output.Model-Average.ResistanceMatrix.tsv    | Pairwise effective resistance distances                                                                                         |
| output.snapDistances.txt                     | Table giving the distance (in km) between input sampling points and nearest graph nodes (useful to diagnose mis-snapped points) |
| output.Model-Average.streamsByResistance.pdf | Map of the model-averaged resistance per km of each reach in the network                                                        |
| output.Model-Best.*                          | As for the output.Model-Average.* files, for the best model                                                                     |
| output.subgraph.net                          | Compressed representation of the subgraph                                                                                       |
| output.Null-Model.tsv                        | Table giving fitness metrics for the distance-only and null (population effect only) models                                     |
| output.varImportance.pdf                     | Bar plot of relative variable importances                                                                                       |
| output.incidenceMatrix.txt                   | Incidence matrix for paths between each pair of samples (only used internally)                                                  |
| output.pairwise.tsv                          | Every pair of sites: genetic distance, river distance (km), and the best and model-averaged models' distances (for SAMC, the mean of both directions) |
| output.varImportance.tsv                     | Table giving the model-averaged relative variable importances for each covariate                                                |
| output.gpkg                                  | The input geodatabase, subset to the reaches in the subgraph (only with `-s`; format set with `-O,--output_driver`)             |
| output.univariateFitness.tsv/.pdf            | Fitness of each transformation and shape for each variable (only with `--gridSearch`)                                           |
| output.fixedParams.tsv                       | Fixed transformations and shapes used during optimisation (only with `--gridSearch` or `--transFile`)                           |

A full set of example outputs, from the commands in the [Example Dataset](#example) section, can be seen in `src/resistnet/data/example_output` (`resistance/` for the standard model, `samc/` for the SAMC model). If using the `--report_all` option, these plots will also be produced for every one of the "kept" models from the Hall of Fame, with naming as `$out.Model-#.PairwiseRegplot.pdf` (etc), where "#" is the row number from the `HallofFame.tsv` table (with 0-based indexing; i.e. 0="best" model; 1=second-best, and so on).


#### $out.HallOfFame.tsv 

The output table `$out.HallOfFame.tsv` contains textual representations of the retained models for a run, with a format like:

```
fitness run_mm_cyr      run_mm_cyr_weight       ... dor_pc_pva      dor_pc_pva_weight       dor_pc_pva_trans        dor_pc_pva_shape        max_resistance ... akaike_weight   acc_akaike_weight       keep
-451.4939698069141      0       -       ... 1       0.7540635366427507      7.0     1.0     144.60309855972295      ... 0.5078641129098956      0.5078641129098956      True
```

The table contains the best model from each of the `-r,--reps` TPE chains. Some of these columns are self-explanatory (i.e., "fitness" is the model fitness, which with the default `-f aic` is the AIC). Other summary metrics included are the Akaike weights, change in AIC relative to the null and "best" models, as well as the other fitness metrics (marginal R^2, log-likelihoods). As in ResistanceGA, the AIC counts both the parameters of the MLPE model (intercept, slope, and two variance components) and the resistance surface parameters: a transformation and shape for each included variable, their weights, and the maximum resistance per km (`max_resistance`; see [The standard model](#standard)). Only relative weights matter (the composite is a weighted mean), so a model with m included variables has m - 1 weight parameters, and 3m surface parameters in all, as ResistanceGA's equation, shape and maximum for each surface. Parameters fixed with `--fixWeight`, `--fixShape` or `--fix_resist` are not counted. The marginal R^2 is computed as in `MuMIn::r.squaredGLMM` (as used by ResistanceGA). Other values in the table include whether or not a variable is included in a model ($var, where $var is the variable name), specified as either "1" (=included) or "0" (=excluded), and the transformation type (=$var_trans), transformation shape parameter (=$var_shape), and weight of the parameter when calculating the composite resistance edges (=$var_weight). For the transformation column, the types of transformations are as follows: 0=Not transformed; 1=Ricker; 2=Reverse Ricker; 3=Inverse Ricker; 4=Reverse-Inverse Ricker (the inverse Ricker of the reversed values, as in ResistanceGA; previously this duplicated the Ricker); 5=Monomolecular; 6=Reverse Monomolecular; 7=Inverse Monomolecular; 8=Reverse-Inverse Monomolecular. In all cases, the larger the shape value, the closer each transformation gets to being linear (=essentially no transformation).

#### Covariate relative importance 

Other outputs that will typically be of interest are the `modAvgWeights.tsv` and `.varImportance.tsv` files, which give the model-averaged weights and importances for all included covariates:

```
# RVI
variable        RVI
dor_pc_pva      0.9999999990242653
tmp_dc_cyr      2.9734278463245265e-06
run_mm_cyr      0.0
sgr_dk_rav      0.0
ele_mt_cav      0.0

# MAW
variable        MAW
dor_pc_pva      0.8740561031325752
tmp_dc_cyr      0.05346755565785958
run_mm_cyr      -
sgr_dk_rav      -
ele_mt_cav      -
```

Note that relative importances only compare the retained resistance models with each other, so some variable will always appear important. To judge whether the landscape variables explain genetic distances at all, compare the AIC of the best model with that of the distance-only model in `$out.Null-Model.tsv`; the Hall of Fame gives this difference for each model as `delta_aic_distance` (positive = the model fits better than distance alone). In this example the best model (degree of regulation, `dor_pc_pva`, i.e. the effect of dams on flow, with a resistance per km from 1 to 145; AIC -451.49) fits much better than distance alone (AIC -386.51), a difference of 65.0:

```
                loglik                  aic                     r2m                     delta_aic_null
distance_only   197.25314955094646      -386.5062991018929      0.21330431591693536     28.126047275811516
null            182.1901259130407       -358.3802518260814
```

Distance is part of every model (see [The standard model](#standard)); in `$out.bestModel.tsv`, the `Contribution` column gives how much of the best model's resistance per km is due to distance (here 0.43) and to each variable (0.57 for `dor_pc_pva`). This short example run is not exhaustive, though here it finds the best single-variable model of longer runs: in three runs of 600 iterations x 8 chains, the best model was degree of regulation (inverse monomolecular, shape 1; resistance 1-145 per km; AIC -451.5) in two, and degree of regulation with runoff (`run_mm_cyr`; resistance 1-584 per km; AIC -458.7) in the third.

#### Effective resistance values 

The model-averaged resistances are computed for each reach in the subgraph (per km: from 1, distance alone, up to the models' maximum resistance), and also output for each individual model if using `--report_all`. A reach's contribution to the path sums is its resistance per km times its length (`--length_col`). 

If you would like to import these into other GIS plotting tools, you can simply perform a left join of the `.ResistanceEdges.tsv` table, using the reach IDs from `--reachid_col` (HYRIV_ID in this example; the column is named EDGE_ID):

```
EDGE_ID Resistance
70605797        88.5442340913543
70606280        90.01565746601429
70606496        91.51181008601205
70606497        91.51181008601205
...
...
```

These are also plotted for simple visualisation on the input spatial network, in the `.streamsByResistance.pdf` files. Pairwise effective values (between points) are also output as tab-delimited text (`.ResistanceMatrix.tsv`).

### Optimisation parameters <a name="opt_params"></a>

`ResistNet` searches the space of models using the TPE algorithm implemented in [`hyperopt`](https://github.com/hyperopt/hyperopt). The relevant options are:

```
  -F, --nfail NFAIL     Number of iterations without improvement to stop
                        (counted after the --nstart random start-up
                        iterations). Default: off (run all --max_iter
                        iterations) (default: None)
  -i, --max_iter MAX_ITER
                        Maximum number of iterations (one model per chain
                        each) (default: 2000)
  -r, --reps REPS       Number of independent TPE chains (default: 10)
  -P, --pweight PWEIGHT
                        TPE prior weight (default: 0.7)
  -S, --nstart NSTART   Initial random evaluations per chain (default: 20)
  -C, --ncand NCAND     TPE expected improvement candidate points (default:
                        48)
  -G, --gamma GAMMA     TPE gamma (0-1; fraction of trials treated as "good")
                        (default: 0.15)
  --fixWeight           Fix all variable weights at 1.0 (default: False)
  --fixShape            Turn off variable transformations (default: False)
  --max_shape MAX_SHAPE
                        Maximum shape parameter (shapes from 1 are searched
                        log-uniformly) (default: 15)
  --min_weight MIN_WEIGHT
                        Minimum weight parameter (default: 0.0)
  --transforms TRANSFORMS
                        Transformations searched (TPE search, --gridSearch and
                        the stepwise selection): monotone (none and the four
                        monomolecular forms, as ResistanceGA's default
                        select.trans "M"; no Ricker humps), all (none and the
                        eight Ricker and monomolecular forms, as
                        ResistanceGA's "A"), or a comma-separated list of
                        codes 0-8 (see the Hall of Fame) (default: monotone)
  --gridSearch          Run grid-search to find fixed transformations
                        (default: False)
  --transFile TRANSFILE
                        Read fixed transformations from file (default: None)
```

For each variable, the search space includes whether it is included in the model, its weight (between `--min_weight` and 1.0), one of the transformations given by `--transforms` (by default no transformation and the four monomolecular forms; all nine listed above with `--transforms all`), and the transformation shape (a whole number between 1 and `--max_shape`, default 15). Shapes are drawn log-uniformly: on the 0-10 scale, small shapes give the most different curves, while large shapes all give nearly linear ones, so small shapes are tried more often. In simulations, this found a narrow optimum at a small shape (a Ricker with shape 3 on a skewed covariate) in 3 of 4 runs, against 0 of 4 when shapes were drawn uniformly from 1 to 100, and cost nothing when the truth was nearly linear (shape 50). As in ResistanceGA (shapes 0.5-14.5), the default maximum is about 15. `--fixWeight` fixes all weights at 1.0, and `--fixShape` turns off the transformations.

`--transforms` sets which transformations are searched, in the TPE search, in `--gridSearch` and in the stepwise selection (see [Variable selection](#selection)): `monotone` (the default: no transformation and the four monomolecular forms, codes 0 and 5-8, as ResistanceGA's own default, `select.trans = "M"`), `all` (no transformation and the eight Ricker and monomolecular forms, as ResistanceGA's `select.trans = "A"`), or a list of codes such as `0,5,7`. (ResistanceGA also treats a Ricker-family fit with a shape above 5 as no effect; `ResistNet` keeps it.) Monotone curves cannot express a hump-shaped effect, but they are less able to fit noise; use `all` where a hump (an effect strongest at intermediate values) is plausible. In the selection study (50 sites, ~1000 RAD loci after filtering, `--likelihood locus`, threshold 6), the false variables selected with all nine transformations had a Ricker-family transformation, mostly with a small shape (all but one, which stood in for a correlated true variable): on the 0-10 scale a Ricker with shape 1 peaks at 1 and is near 0 by 5, close to an on/off switch for the few reaches where a skewed variable is low but not zero. Over 57 simulated datasets with no effect or two monotone effects, `monotone` selected 1 false variable against 2 (in 2 datasets) with `all`. Both missed the two true variables in one dataset, where dropping them together cost 4.6 AIC with `monotone` and 8.7 with `all`, less than the 12 two variables must earn. It found the same model for the real Neosho madtom data (lake volume, inverse monomolecular). Its cost is hump-shaped effects (Ricker, shape 3): a strong hump on pasture alone was found in 6 of 6 datasets with `all` and in none with `monotone`; one on forest alone in 6 of 6 and 5 of 6 (a monomolecular curve can follow part of a hump); a weaker hump on pasture beside a decreasing forest effect in 6 of 13 and none. So a selection without the Ricker family (`monotone` or a list of codes without 1-4) is followed by a hump check: each candidate's AIC gain with a Ricker-family transformation, added to the selected model or in place of a selected variable's own transformation (refitted). The gains are written to `$out.selection.json` (`hump_check`). Where one is at least `--select_thr`, the selection is rerun with the Ricker family added to the transformations searched, from the selected model with that humped form and from distance alone, and the rerun's selection is kept if its criterion is lower (by more than 0.1, as any step of the search). Both selections are in `$out.selection.json` (`hump_rerun`), and the log and the report say which was kept. The TPE search is not rerun. `--no_hump_rerun` turns the rerun off and leaves a note suggesting `--transforms all`. On the same datasets (threshold 6), the check flagged the strong humps in 6 of 6 (pasture) and 6 of 6 (forest) and the weaker one in 3 of 13, and flagged 1 of the 72 datasets without a hump (none at 8). At 10-34 sites (150 datasets without a hump), it flagged 7: in 4 a Ricker form of forest, a true variable the selection had missed, and in 3 a variable with no effect. In full runs on those 150, the rerun was kept in 5 of the 7: it added forest in 3 (GDP, the other true variable, was still missed) and a false variable in 2 datasets without an effect (stream gradient and forest, which gained 6.9 and 6.1 AIC with a Ricker form, just over the threshold). The check took 10-27 seconds (median 17) after the selection. On 24 datasets with a random humped effect (one of the four Ricker forms, shape 1-8; alone in 12 and beside a random monotone effect in 12; full runs as below), the check flagged 13 and the rerun was kept in 11 of them. With the rerun the default selection was exact in 13 of the 24, as `--transforms all`, against 8 without it, and held a false variable in 1 (`all` 2). Of the 73 full runs on monotone truths in the validation below (37 fixed and 36 random truths), the check flagged 3: the rerun added road density, a true variable the selection had missed, in one, gave PET (selected, true) a humped form in another, and added PET, a false variable, beside the true pair in the third. In flagged runs the rerun took a median of 5.3 minutes (at most 28). The validation below counts the selection before the rerun, except where it says otherwise.

Each of the `-r,--reps` chains is independent, and up to `-i,--max_iter` x `-r,--reps` models will be evaluated in total. Because the best model from each chain is retained in the Hall of Fame, `-r,--reps` also sets the number of models available for model-averaging. `-t,--procs` only sets how many models are evaluated in parallel.

Optionally, transformations can be chosen for each variable separately before the TPE search. With `--gridSearch`, every combination of transformation and shape (up to `--max_shape`) is evaluated for each variable on its own (results are written to `$out.univariateFitness.tsv`, with heatmaps in `$out.univariateFitness.pdf`). The best transformation and shape for each variable are then fixed during the TPE search, which still optimises which variables are included and their weights (and the maximum resistance per km; the grid search uses 100, or `--fix_resist`). Fixed transformations can also be read from a file with `--transFile`: either a previous `$out.univariateFitness.tsv` (the best values are selected), or a tab-delimited table with columns `variable`, `transform`, and `shape` (e.g., a previous `$out.fixedParams.tsv`). Columns `sel` and `weight` can also be included, to fix whether variables are included and their weights.

Note that the "right" parameters will vary by context, and you should not necessarily just run using the defaults!


### The standard model <a name="standard"></a>

The standard model (`--model resistance`, the default) predicts genetic distances from the resistance summed along the river between sites (the effective resistance, which on a river network is the sum of the reaches' resistances along the path). Each reach's resistance is built as follows:

* Each selected variable (aggregated over the reach as given in the variables file) is rescaled to 0-10, transformed (see [$out.HallOfFame.tsv](#outputs) for the transformations), and rescaled to 0-1.
* The variables are combined as their weighted mean, the composite (0-1).
* The resistance per km is 1 + (K - 1) x composite: 1 where the composite is 0, up to the maximum resistance per km K, which is optimised (log-uniformly from 1 to `--max_resist`, default 1000; or fixed with `--fix_resist`).
* A reach's resistance is its resistance per km times its length (`--length_col`).

This is the formulation of [ResistanceGA](https://github.com/wpeterman/ResistanceGA) ([Peterman 2018](https://doi.org/10.1111/2041-210X.12984)), for reaches of different lengths. In ResistanceGA, each continuous surface is 1 + max x f(x), the surfaces are summed (and divided by their minimum), and the conductance between neighbouring cells is divided by the distance between them (`geoCorrection` in gdistance), so each step costs resistance x distance: resistances are per unit of distance. `ResistNet`'s resistance per km equals ResistanceGA's combined surface (up to a constant factor, which doesn't change the fit), with K - 1 and the weights in place of each surface's maximum (the tests check this against ResistanceGA's own functions, to 1e-12), and the AIC counts the same number of parameters (3 per variable). Distance is therefore always part of the model: K = 1 is the `distance_only` reference model (isolation by distance), and a large K means the variables dominate. How much of the resistance per km is due to distance and to each variable, averaged over the network's km (as ResistanceGA's `p.contribution`), is given in the `Contribution` column of `$out.bestModel.tsv` (with a `distance` row), and each model's AIC difference from distance alone in the Hall of Fame (`delta_aic_distance`). Because distance is already included, `LENGTH_KM` should not be used as a covariate.

In earlier versions of `ResistNet`, each reach cost its composite value (rescaled to 0-1) whatever its length, so distance could only enter as a covariate (e.g. `LENGTH_KM`). Reaches can differ in length by more than an order of magnitude (0.4-13.6 km in the example data), so that formulation counts a short reach the same as a long one. It is no longer available: it fitted worse, and it is not ResistanceGA's formulation. On the example data, full searches (600 iterations x 8 chains, three seeds) found slightly better models per km (best AIC -458.7, median -451.5) than per reach (best -455.1, median -451.2; with `LENGTH_KM` among the candidates, best -452.4, median -450.0; it was never selected, per km or per reach). In simulations with the full search, AIC preferred per km in 9 of 12 datasets simulated per km (by a median of 4.5-10 AIC), and the two tied on data simulated per reach with `LENGTH_KM` as a covariate (within 3.7 AIC); only data simulated per reach with no distance at all favoured per reach (4 of 4, by 1.2-7.9).


### Variable selection under the network likelihood <a name="selection"></a>

The TPE search scores models by MLPE's AIC, as ResistanceGA does. On a river network that AIC overstates the evidence for extra variables: every pair of sites is joined by a single path, so pairs whose paths share reaches share those reaches' drift, and their genetic distances are correlated far beyond MLPE's site effects. MLPE counts that shared noise as independent evidence, and a spurious variable that happens to line up with it gains AIC. In a simulation study (two river networks, 34 sites, 1000 simulated loci, an exact coalescent simulator and RangeShifter), the TPE search's best model was exactly the true set of variables in 5 of 27 datasets with 1- or 2-variable truths, and held a variable not in the truth in 22. (On a landscape grid this matters less: there, many paths join two sites.)

So, for the standard model, the TPE search is followed by a stepwise selection under a likelihood that includes the network's noise structure (`resistnet.network_likelihood`):

y = b0 + b1 x + e, Var(e) = s<sup>2</sup> (S + tau ZZ' + eta A D A')

with x the model's resistance distance (centred and scaled), ZZ' MLPE's site effect, A D A' a reach effect (A: the reaches on each pair's path; D: each reach's resistance under the model relative to the mean, so a reach adds drift in proportion to its resistance), and S the sampling covariance of the genetic distances. With S = I and eta = 0 it is MLPE. `--likelihood` chooses S:

* `locus` (the default with `--vcf` or `--locus_components`): S measured from the data's own loci: each SNP's Weir & Cockerham F<sub>ST</sub> numerator and denominator per pair, jackknifed over blocks of linked SNPs (the SNPs of one VCF CHROM, e.g. a RAD locus) with shrinkage (`resistnet.noise_cov`). With `--vcf` these are computed here with `autoStreamTree` (>= 1.2.0), from the VCF after SNPio filtering (below); `--locus_components` reads `autoStreamTree`'s own `--locus_components` output (`<out>.locusComponents.npz`) instead.
* `reach` (the default with a distance matrix alone, `-g`): S = I, MLPE plus the reach effect only. Without per-locus data the noise covariance cannot be measured, and the selection loses power, not reliability. In the simulation study (the datasets of the full selections and fewer sites below, scored both ways), `reach` was as exact as `locus` without an effect (30 of 30 at 50 sites; 70 of 75 at 10 to 34 sites, against 72 of 75), but found both of two true variables in 13 of 27 datasets at 50 sites (`locus` 25 of 27), 7 of 25 at 34 sites (18 of 25) and 5 of 25 at 20 (9 of 25). In 8 of the 27 at 50 sites it chose one variable correlated with a true one (population density, r 0.86 with GDP, in 7) in place of one or both, a choice its criterion preferred over the true pair or nearly tied with it (within 0.6). Give the per-locus data (`--vcf` or `--locus_components`) whenever you have them.
* `mlpe`: no selection; only the TPE search's models (ResistanceGA's procedure).

With `--vcf`, the SNPs are first filtered with [SNPio](https://github.com/btmartin721/SNPio), and both the genetic distances and the per-locus terms come from the filtered VCF (`$out.filtered.vcf.gz`; SNPio's report in `$out_snpio_output`). In order: biallelic SNPs only; individuals missing more than `--max_missing_ind` of the SNPs (default 0.9); SNPs missing in more than `--max_missing_locus` of the individuals (0.8) or, when set below 1, in more than `--max_missing_pop` of the individuals of any site (off by default); SNPs with a minor allele count below `--min_mac` (2: singletons, which in real data are enriched for sequencing errors) or, when set, a minor allele frequency below `--min_maf` (off by default); monomorphic SNPs. `--no_filter` uses the VCF as it is. The defaults are light on purpose. In simulations (50 sites, 4-12 diploid individuals per site, RAD loci with missing data and allele dropout), filters that discard data cost power, and severe ones also let false variables in. From the same raw data (2200 RAD loci), the common thresholds (SNPs missing in at most 0.5 of the individuals and 0.75 of any site's, minor allele frequency 0.05) kept 815 loci, the defaults 1717. At the true 4-variable model, an average of 1.4 vs 2.8 of the 4 variables cost more than 6 AIC to drop. Neither had a false variable gaining 6. Stricter missing-data limits (0.5 per individual, 0.2 per SNP, 0.5 per site) kept 342 loci, and 2 of 20 datasets had a false variable gaining more than 6. The simulation's missing data are random apart from allele dropout. Real data may need stricter filtering for reasons it does not model (paralogs, low-coverage loci): filter those upstream, or raise the thresholds, at a cost in loci. All the SNPs of a CHROM are kept: S is jackknifed over CHROMs, which accounts for linkage within a RAD locus.

The selection minimises AIC + `--select_thr` x (number of variables) (default 6): a variable must improve the AIC by at least 6 to enter and cost at least 6 to leave. Each candidate model is fitted directly (weights, shapes and K by bounded Powell from warm starts, transforms by coordinate search over those given by `--transforms`, tau and eta by maximum likelihood). The search has two stages, as validated: first at threshold 2 from two starts, the TPE search's best model and distance alone (backward and forward steps, swaps of each selected variable for its likely stand-ins, a two-move check: two variables dropped together (only when the Ricker family is searched; see below), or one dropped and another swapped, and a pair add: two unselected variables added together, to the model or in place of one of its variables); then each start's end at `--select_thr` (variables that cost less are dropped, and the search runs again), keeping the selection with the lower criterion. Dropping two variables together matters because a pair can each cost more than the threshold to drop and less than twice it together, as two false variables fitting the same noise did in the simulations; by the same rule it drops a true pair that costs less than twice the threshold. In the simulations it decided the result only where both starts ended holding the pair: with all nine transformations in 3 of 97 datasets (two false pairs removed, one true pair lost); with `monotone` in none of 97 at 50 sites and in 2 of 75 two-variable datasets at 10-34 sites, where it lost the true pair both times and never removed a false one. So the pair drop is done only when the Ricker family is searched (`--transforms all`, or the hump rerun); under `monotone`, a pair whose variables each cost more than the threshold to drop is kept by the start that holds it. The two starts' ends are still compared on the criterion, so where such a pair beats distance alone by less than twice the threshold, distance alone (or whatever the other start ended at, if it scores better) is selected. In 5 datasets from independent simulators (see the validation below) where the pair drop had fired under `monotone`, turning it off changed none of the selections: in 4 the other start's end scored better (a true pair that beat distance alone by 7.7-9.3 AIC, or a single false variable that scored better than the true pair), and in one a drop-and-swap reached the same model. The low first threshold lets the search take small first steps, which a search at 6 would not take. Two variables that gain nothing alone need the pair add: in the simulations, forest and GDP each gained about 0 AIC when added alone (to distance or to a stand-in) and 20-40 together. Without the pair add, the search from distance alone stopped at distance or at one stand-in (population density, which follows GDP) and found both in 27 of 102 two-variable datasets, against 53 when it also started from the true model. With it, the search from distance alone found both in 52 of 102, and its selections differed from those that also started from the true model in 4 of 247 datasets. Each pair is fitted from the two variables' single-add fits and the 8 best have their transforms searched (a variable that gains nothing alone has no settled transformation of its own, so a true pair's first fit fell 7-9 AIC short of its searched fit and ranked 5th to 8th in two of 439 simulated datasets; searching the 8 best found both pairs and changed no other selection), and a pair is taken only if it lowers the criterion at `--select_thr`, in the first stage as well, so that the low first threshold cannot let in weak pairs. Every pair of unselected variables is fitted (45 for 10 candidates; as ResistanceGA's `all_comb` fits every combination of surfaces up to a given size, here pairs only, added to the current model), so a selection that ends at distance alone took about 50 s instead of 17 at 50 sites.

Validation, by simulation with known truth (threshold 6; GDP and population, which the simulations cannot tell apart, scored as one variable):

* **SNP data as from a RAD study.** 50 sites on the Black River network, 4-12 diploid individuals per site, 2200 RAD loci with missing data and allele dropout, filtered with the defaults (about 1700 loci and 3600 SNPs kept); 20 datasets. At the true model, no other variable gained 6 AIC in any dataset (largest gain 5.3). The true variables cost more than 6 to drop in 5 of 5 one-variable and 10 of 10 two-variable datasets. In the four-variable datasets (weights 0.4 to 0.1), 14 of 20 cleared 6: lake volume and population density always, GDP in 3 of 5, forest (weight 0.1) in 1 of 5. With the common thresholds (815 loci kept) that fell to 7 of 20, and with `reach` on those data to 4 of 20 (and 7 of 10 for two variables). The measured S did as well as or better than an S simulated under the true network.
* **Full selections, SNP data.** The same simulation with 1300 RAD loci per dataset (about 1000 kept by the default filters), the selection started from distance alone only (a real run also starts from the TPE search's best model), with the default `--transforms monotone`: exactly the true variables in 30 of 30 datasets without an effect, 5 of 5 with one variable, 25 of 27 with two and 5 of 5 with one decreasing effect. One of these 67 gained a false variable (pasture, which also gained 8.7 when added to the true model); in another the two true variables together beat distance by only 4.6 AIC, under the 12 they need, and both were dropped. With four weak variables (weights 0.4 to 0.1; 5 datasets), the selection kept GDP or population alone in 3 and lake volume with population density in 2, and never a false variable: after their parameters, the true model did not beat these on AIC. With `reach` on the same 67 datasets, 53 were exact: all 40 with no or one variable, 13 of the 27 with two (see `reach` above). With about 4000 loci kept (12 datasets), no false variable gained more than 3.4 when added to the true model, and all four variables cleared 6 in 2 of 3 four-variable datasets. The selection was exact in 11 of the 12, with all four variables in 2 of 3 (the third missed population density) and no false variable.
* **Full runs.** `runResistnet.py` as a user would run it, on 37 of these datasets (10 without an effect, 27 with two variables): the VCF and popmap with SNPio's default filters, a short TPE search (`-i 300 -r 4`), then the default selection from the TPE search's best model and from distance alone. The selection was exact in 10 of 10 and 25 of 27, the same selections as from distance alone above (before the hump rerun; with it, 24 of 27: the rerun added PET, a false variable, in one, see `--transforms` under [Optimisation parameters](#opt_params)). The TPE search's best model (under MLPE) was exact in 0 of 10 and 5 of 27, and held a false variable in 32 of 37 (up to 8 variables).
* **Random truths.** The two-variable datasets above all share one truth (GDP + forest), the one the defaults were set on. As a check on truths they were not set on, 36 were drawn at random, one dataset each, in the same design (50 sites, 1300 loci, from distance alone): 12 with one variable and 24 with two (a random pair of the 10 candidates, each with a random monotone form, shape 1-8 and weight 0.3-0.7). Of the 43 true variables that cost more than 6 to drop at the true model, the selection found 42 (the other cost 6.1). The 17 that cost less were missed, as the threshold intends: in 7 of these datasets the drawn forms left the truth's resistance correlated above 0.99 with river distance, nearly no effect. Exactly the true variables in 10 of 12 and 12 of 24. One dataset gained a false variable (pasture, which also gained 7.7 when added to the true model). The selection's criterion was never more than 0.01 above the true model's. The full program on the same 36 (the selection run from both distance alone and the TPE search's best model; the TPE start gave the result in 16) made the same selection in all 36 (before the hump rerun: it ran in 2, keeping the same variables in one and adding road density, the true variable that cost 6.1, in the other), while the TPE search's best model alone held a false variable in 26. With `reach` on these data, 18 of the 36 were exact: fewer true variables cost more than 6 to drop (36, against 43 under `locus`), and it found 35 of them; one false variable entered in each group, and each also gained more than 6 when added to the true model under `reach` (forest 9.7, population 7.6). With 20 candidates in place of 10 on the same 36 datasets (10 more HydroATLAS attributes: elevation, slope, temperature, precipitation, clay, sand, cropland, human footprint, discharge, soil organic carbon), 34 selections were unchanged. In the other 2 precipitation entered (Spearman 0.89 with runoff): in one in place of runoff, a true variable, which it beat by 1.8 AIC (runoff was listed as the close alternative), and in the other in place of pasture as the false variable (it gained 12.1 when added to the true model). The selection took about 1.8 times as long. On a second network, the Neosho (34 sites, its own 10 candidates with cropland in place of population density), 36 more random truths drawn the same way (12 with one variable, 24 with two): the selection found all 27 true variables that cost more than 6 to drop at the true model, and no false variable entered in any dataset. It was exact in 11 of 12 and 6 of 24; every true variable it missed cost less than 6 (with fewer sites, and many of the drawn forms close to river distance, r above 0.99 in 12 of the 24 pairs).
* **Data that depart from the model.** The same design (`monotone`), 8 datasets without an effect and 8 with two variables for each of three departures that the likelihood does not model. Population density varying at random among reaches (log sd 0.7, about a twofold spread): no false variable without an effect; with two variables, 12 of the 16 true variables were missed and 3 false variables entered (in 2 datasets). Random density acts as random resistance: in 3 of the 8 two-variable datasets it erased the true variables' signal, and in 2 the true pair gained only 9.8 AIC together, under the 12 two variables need. Density following river size: see choosing the candidates, below. Gene flow biased downstream (0.01 per km): close to the rate without bias (2 false variables in 16 datasets, both road density, and 4 of 16 true variables missed). In every dataset the selection's criterion matched the true model's (within 0.11) or beat it, so these are limits of the data and of the model, not of the search.
* **Fewer sites.** The same design (`monotone`, about 1000 loci kept) on 10, 20 and 34 of the 50 sites (each set within the next), 25 datasets without an effect and 25 with two variables at each size. Without an effect, the selection was exact in 25, 24 and 23 of 25 (one false variable in each of the others), close to the rate at 50 sites, so the threshold of 6 holds at these sizes. With the two variables, it was exact in none of 25 at 10 sites (distance alone in 19), 9 of 25 at 20 and 18 of 25 at 34, against 25 of 27 at 50. Every false variable in those datasets stood in for a missed true one. In every dataset the selection's criterion matched the true model's (within 0.25) or beat it: with fewer sites the data, not the search, lose the variables. The full program on the same 150 datasets (as in the full runs above: the VCF with the default filters, a short TPE search, the selection from both starts, then the hump check and rerun): before the rerun, the same selections as from distance alone in 148 (in one at 34 sites the TPE start found the true pair where distance alone had stopped at distance; in one at 10 sites it gave a different wrong set). With the rerun (kept in 5 of the 150, see `--transforms` under [Optimisation parameters](#opt_params)), it was exact in 25, 23 and 22 of 25 without an effect and in 1, 10 and 19 of 25 with the two variables (0, 9 and 19 when the pair drop was also done under `monotone`: it removed the true pair in the other two, and changed no other selection). A whole run took a median of 4.5 minutes, at most 22.
* **Uneven sampling.** The 36 random truths above (50 sites, 1300 loci, from distance alone) simulated again with 2-14 individuals per site in place of 4-12: the same mean (8), but 3 to 13 sites per dataset with only 2 or 3 individuals. The selection found all 43 true variables that cost more than 6 to drop at the true model, and was exact in 11 of 12 one-variable and 10 of 24 two-variable datasets (10 and 12 with even sampling). A false variable entered in 3 datasets (1 with even sampling): in two it also gained more than 6 when added to the true model (forest 13.8, GDP 9.1), and in the third population density stood in for GDP, which cost only 4.5 to drop. The selection's criterion was never more than 0.05 above the true model's. S is shrunk toward a common variance (Ledoit-Wolf); shrinking it toward each pair's own variance instead gave the same selections in 165 of 169 datasets (these 36, the 36 with even sampling and 97 with fixed truths, humps included) and the same number of false variables here, so the default stays.
* **Independent simulators.** The datasets above come from one simulator, an exact structured coalescent on the network's demes. As a check that it does not favour the method, 133 of them (the 36 random truths and 47 datasets with no effect or two variables at 50 sites, and 50 at 20 sites) were simulated again with [msprime](https://tskit.dev/msprime/docs/) (the same truths, sites, sample sizes, missing data and allele dropout, under a structured coalescent with the same migration rates), and 16 datasets with [RangeShifter](https://rangeshifter.github.io/), an individual-based simulator that shares none of the model's assumptions (34 Black River sites, 1000 loci with up to 10 alleles each, 6000 generations; 4 seeds each of no effect, GDP alone, GDP + forest, and four variables). The full program (as in the full runs above) was exact on 101 of the 133 msprime datasets and on 99 of the originals (the same class in 99; a false variable in 13 and 9). The data matched: the genetic distances correlated with the true resistance at 0.968 under both (medians). On the RangeShifter data it was exact in 10 of 16: in 4 of 4 with GDP alone, 3 of 4 without an effect (road density, just over the threshold, entered in the fourth) and 3 of 4 with GDP + forest (in the fourth the pair beat distance alone by only 8.4 AIC, under the 12 two variables need). The four-variable truth was not recovered in any seed, and could not be: pasture cost less than 6 to drop at the true model in all four, and in two a false variable (stream gradient, PET) gained more than 6 when added to it.
* **When the data identify the truth.** Over the 331 datasets above with a calibration at the true model, the truth was identifiable by the selection's criterion in 215: every true variable cost more than 6 to drop, no other variable gained more than 6 when added, and the true model beat distance alone by more than 6 per variable. Single drops do not show this last condition: a pair can each cost more than 6 to drop and gain less than 12 together. The selection found the truth in 211 of the 215; in the other 4 its criterion matched the truth's (within 0.11, in 2) or beat it (by 3.5, with a stand-in variable, in 2). On the independent data, the full program found the truth in 10 of 11 identifiable RangeShifter datasets, in 97 of 98 identifiable datasets from the original simulator, and in 100 of 108 on their msprime twins. In 5 of those 8, the truth was among the close alternatives (within 2.7 of the selection's criterion), and in the other 3 a false variable gained more under the default filters than under the calibration's. Of the datasets where the truth was not identifiable (too few sites or loci for a pair, weak effects, humps under `monotone`, departures from the model), the selection found it in a few at the boundary (3 of 116, and 1, 2 and 0 of the 25, 35 and 5 independent ones). What the selection misses is, almost always, what the data do not show.
* **Earlier study.** Two river networks, 34 sites, 1000 simulated genealogies per dataset read without mutational noise (more informative than 1000 RAD loci). The selection found exactly the true variables in 27 of 27 datasets with 1- or 2-variable truths under `locus` and 25 of 27 under `reach`, against 5 of 27 for the TPE search's best model under MLPE.

How much data: at 50 sites, one or two variables were found with about 1000 RAD loci after filtering (with 342, half the two-variable datasets lost a variable). With fewer sites and the same loci, the two variables were found in 18 of 25 datasets at 34 sites, 9 of 25 at 20 and none at 10. At 20 sites, more loci made up for the fewer sites and more individuals did not. With about 4000 loci kept (4-12 individuals per site), both variables were found in 24 of 25 datasets. With 12-20 individuals per site and about 1000 loci, they were found in 15 of 25, and a stand-in entered in 7 (runoff in 5). With more individuals each true variable cost more than 6 to drop at the true model in 49 of 50 cases, but a correlated candidate fitted nearly as well. Without an effect, both designs were exact in 25 of 25. A four-variable model with weak effects was not resolved with about 1000: after its extra parameters, the true model's AIC was at most 1.4 better than that of one strong variable. With about 4000, all four variables cleared 6 at the true model in 2 of 3 datasets, and the selection found all four in those 2. In the earlier study, more sites helped more than more loci.

Close alternatives: after the selection, the other sets of variables fitted during the search whose criterion (AIC + `--select_thr` per variable) is within 4 of the selection's are listed, in the log and in `$out.selection.json` (`alternatives`: each set's variables, AIC, and criterion minus the selection's). They come from fits the search already made, so they cost nothing, but a set the search never fitted cannot be listed. A listed set is one the data do not separate from the selection by much, not evidence for that set. In the simulation study (the 247 datasets of the full selections and of fewer sites above), the list was empty for 150 of the 169 exact selections and held something for 47 of the other 78, among them the true model in 18. The lists were short: one or two sets in most, at most 8.

Choosing the candidates: genetic resistance reflects how many animals live in a reach as well as how easily they move through it (in isolation-by-resistance terms, a reach resists in proportion to 1 / (density x movement)), so a reach holding fewer animals resists more. In simulations where population density followed river size (deme sizes proportional to the square root of discharge; 50 sites, about 1000 RAD loci after filtering, 16 datasets with no effect or two), every selection added a variable not in the truth. With the 10 usual candidates it was stream gradient in 15 of 16 (small streams are steep), which would read as a barrier. With HydroATLAS's discharge also offered, gradient still won in 14 of 16. With log discharge also offered, river size (log discharge in 14, discharge<sup>-1/2</sup> in 2) was selected in 16 of 16 and gradient never. So include a measure of river size among the candidates, and give a variable whose effect should scale with orders of magnitude (discharge, catchment area, population) on a log scale. Transformations act on each variable rescaled to its range in the network (0-10). Half the reaches lie below 3.5% of raw discharge's range, so no transformation of it takes the shape of a size effect. `ResistNet` prints a note naming candidates whose median reach lies in the lowest 5% of their range. A true variable that itself follows river size can still be lost: forest cover, high in the headwaters, was missed in 7 or 8 of the 8 two-variable datasets whatever was offered.

Outputs (in the resistance model's folder):

* `$out.selected.tsv`: the selected model, one row per variable (weight, transform, shape, and the AIC cost of dropping it), with its maximum resistance per km, AIC and likelihood;
* `$out.selected.edgeResistance.tsv`: each reach's resistance under the selected model (`resistance`, over the reach's length, and `resistance_per_km`);
* `$out.selected.modelSpec.json`: the selected model in `$out.modelSpec.json`'s format, to apply it to another network with `predictResistnet.py`;
* `$out.selection.json` and `$out.selection.log`: the search (both starts' paths and ends, every step's AIC changes, tau and eta, the shrinkage of S), the close alternatives and, without the Ricker family, the hump check and its rerun (see `--transforms` under [Optimisation parameters](#opt_params)).

The Hall of Fame and the model-averaged outputs remain those of the TPE search under MLPE. The report shows the selected model first (its variables, AIC, the cost of dropping each, the close alternatives, the hump check and whether its rerun was kept, its response to each variable and a map of its resistances), then the TPE search's. Selection is not run with `--fixWeight` or `--fixShape`, and applies to the standard model only (not yet to SAMC or the coalescent model). In the simulation study (50 sites, 10 candidate variables, all nine transformations, one core of a laptop busy with other runs), a full selection took from half a minute to 22 minutes (median 3) with all nine transformations (measured before the pair add), and with `monotone`, in the full runs above, a median of 1.4 minutes without an effect and 4.7 with two variables, at most 10.

```
  --likelihood {locus,reach,mlpe}
  --select_thr SELECT_THR   (default: 6.0)
  --no_hump_rerun
  --locus_components LOCUS_COMPONENTS
  --max_missing_ind 0.9 --max_missing_locus 0.8 [--max_missing_pop P]
  --min_mac 2 [--min_maf F] [--no_filter]
```


### Directional models (SAMC) <a name="samc"></a>

Effective resistance (circuit theory) is symmetric: moving from A to B costs the same as moving from B to A. With `--model samc` (or `--samc`), `ResistNet` instead models movement as a spatial absorbing Markov chain (SAMC; [Fletcher et al. 2019](https://doi.org/10.1111/ele.13333)), as in the [samc](https://cran.r-project.org/package=samc) R package ([Marx et al. 2020](https://doi.org/10.1111/ecog.04891)), translated from raster cells to the river network:

* samc's states are raster cells of equal size. Here they are the points of a lattice of the river: the nodes of the network (where reaches meet, and the sites, which are snapped to nodes) and points splitting each reach into pieces of about `--cell_km`, so that every step covers about the same distance. The default cell is the network's shortest reach, which is its native resolution: HydroRIVERS reaches are built on a 15 arc-second grid, and the shortest reach is one pixel (0.36-0.37 km on the example rivers). A reach shorter than the cell would become one short link that the walk over-weights, so passage times converge from about that cell down (within about 1 AIC of much finer cells for distance, flow and symmetric variables); the cell is raised only if the lattice would have more than 20000 states. The network includes the reach downstream of the outlet (found using the `--infer_origin` attribute, `NEXT_DOWN` by default) and one reach beyond each terminal sample site.
* Each reach's resistance per km is the standard model's (ResistanceGA's surface: 1 + (K - 1) x the weighted mean of the transformed variables, K optimised from 1 to `--max_resist`, default 1000 as for the standard model, or fixed with `--fix_resist`; see [The standard model](#standard)). Points inside a reach take its resistance; a node takes the length-weighted mean over the half-pieces of river around it, as a raster cell over a confluence would.
* As in samc, a walker moves between neighbouring points with conductance 1 / (mean resistance of the two points x the distance between them), normalised over its neighbours and scaled by 1 - absorption. Reaches meeting at a node are all neighbours through it.
* By default nothing absorbs the walker (`--samc_absorption none`), so the passage times are hitting times. With `--samc_absorption sites`, a walker at a site is absorbed with probability 1/(2 Ne) per step, the probability that two lineages coalesce; effective population sizes can be provided per sample with `--sizes` (a tsv with columns `sample` and `size`), otherwise all sites have Ne = `--ne` (default 100).
* A *flow* term can make moving upstream harder or easier: each move's weight is multiplied by exp(-rate x km moved upstream). A positive rate makes the walker's upstream moves harder, a negative rate easier. samc's transition functions can depend on the order of the two cells, so this is a samc model with position along the river as the variable. The rate is per km and is not rescaled to the network, so it means the same in any watershed. Whether the flow term is included, its direction and its rate (from 0.001 to `--max_flow` per km; by default 15 / the network's span, the distance from the outlet to the furthest point, so that the total asymmetry 2 x rate x span is at most 30: fitted rates on three test rivers stayed within 17 on that scale, and the coalescent model's equations stay accurate up to about 30) are optimised, unless `--fixFlow` is used (no flow term). A model can consist of the flow term alone.
* Variables can be *directional* (considered unless `--fixAsym` is used): instead of adding to the resistance, a directional variable makes moving towards its higher (transformed) values harder, and the reversed transformations make it easier (the Hall of Fame and model descriptions give the effective direction in the raw values). Its values change along the river from point to point, as they would across raster cells: each reach's value at its middle, each node's the length-weighted mean of the half-pieces of river around it, and linear in between. Each move's weight is multiplied by exp(-strength x span x (x<sub>to</sub> - x<sub>from</sub>)), with x the variable's transformed values (0-1), span the distance from the outlet to the furthest point (km) and strength = its weight x `--max_flow` (per km, as the flow rate). This is again samc's transition function of the order of the two cells; the flow term is the special case of a variable rising steadily from the outlet to the furthest point (strength = rate). Directional variables are not part of the resistance surface: the maximum resistance per km and the relative weights are the symmetric variables'.
* The distance from site i to site j is the conditional first passage time (CFPT): the expected number of steps to reach j, given that it is reached before absorption elsewhere (as `samc::cond_passage` in R). The two directions between a pair of sites are combined (`--samc_pairs`: their mean, the default, or their maximum) and fitted to the genetic distances with MLPE. With no resistance, flow or absorption, the mean of the two passage times is exactly the network distance, so SAMC's distance model is isolation by distance; the maximum is distance times an effect of position (on a line, pairs near either end get up to 1.86 times their distance), which resistance surfaces and the flow term can then absorb.

This translation is checked against samc itself: for a small river drawn on a raster, samc's transition matrix and passage times, built by samc from the raster, equal the lattice's, with a resistance surface and with a directional potential (samc's transition function exp(-(x<sub>to</sub> - x<sub>from</sub>)) of the potential of the two cells; `tests/resistnet/test_lattice.py`).

**Reading the flow rate.** Genetic distances are symmetric, so a direction can only show through how distances vary along the river. We tested this with simulations of known gene flow (msprime stepping-stone models on the example network and the SMB Black River network, 400 SNPs, migration biased downstream or upstream by up to 0.05 per km, with and without a barrier). With no absorption and the maximum of the two directions (then the default), the fitted rate had the sign *opposite* to the bias of gene flow in 29 of 32 biased datasets, never the same sign, and found a direction in 5 of 24 datasets without bias: **the walker moves like a lineage traced back in time, so a negative rate means gene flow biased downstream.** The rate is attenuated (about a fifth to a tenth of the bias) and, with a barrier that the model does not represent, the direction was missed in half of the biased datasets. With absorption at the sites or the mean of the two directions (the formulation of earlier versions), the fitted direction did not follow the truth (directions were found in most datasets without bias). Later simulations changed the default to the mean. On the coalescent model's exact expectation and on an individual-based simulation (RangeShifter, Black River network) with gene flow biased downstream, the sign was right with the mean as with the maximum. On 20 unbiased replicates from the coalescent model (msprime on its lattice of a 168 km line, deme sizes following the length of river), the mean found a direction (AIC gain above 6) in 7, as often as the coalescent model's own flow term, and the maximum in 1; but the maximum's distance model fitted those data 231 AIC worse than distance, and on other simulations resistance surfaces and the flow term took up its position effect. On 10 unbiased replicates on the Black River network, the maximum found a downstream direction in 8 and the mean in 1; with gene flow biased downstream (0.01 per km), both had the right sign in all 10. On the line, where a uniform bias leaves little trace in the genetic distances, the mean claimed the reversed direction with a gain above 25 in 5 of 40 biased replicates, the maximum in none. In full searches on the Black River, the mean often chose a directional variable pointing the same way instead of the flow term. With either, the gain overstates the evidence (below). In simulations with less information (200 SNPs) the direction was mostly missed but never reversed. An AIC gain above 2 found a direction in about a fifth of the datasets without bias, where a likelihood-ratio test at that level would expect one in twenty, so pairwise MLPE overstates the evidence: a gain of 6 or more removed the false positives of the noisier simulations without losing a true one. Gradients along the river (e.g. temperature, which rises downstream) and changes in population density can mimic a direction: in the stepping-stone simulations, whose deme sizes did not follow the length of river, false directions reached gains of 25. Treat the flow term as suggestive, report it alone and with the chosen covariates, and represent known barriers in the model.

**Reading directional variables.** We tested them in the same way, with gene flow biased by stream gradient (`sgr_dk_rav`: migration into a reach with a higher gradient multiplied by exp(beta x the change in its 0-1 values), beta from -2 to +2) or along the river (0.03 per km either way), on the example network and the SMB Black River network (a finite-volume stepping-stone model of the river, 400 SNPs and 4 replicates, and the exact expectations of that model and of the stepping-stone model above), each searched over stream gradient, runoff and elevation, symmetric or directional, with the flow term. The walker again moves like a lineage: gene flow biased towards higher values shows as moving towards higher values harder. Without bias, a directional variable was in the best model in 1 of 8 replicates (none of 4 exact datasets). With bias, stream gradient was directional in the best model with the right effective direction in 6 of 32 replicates, the wrong one in 2 and a mix in 1; 5 of the 6 had the strongest bias towards lower gradient, and a bias towards higher gradient was never recovered (the 2 wrong were among those 16). Without noise, 5 of 16 biased datasets were right and none wrong. With gene flow biased along the river instead, a directional variable entered the best model in 5 of 16 replicates. Fitted alone and compared with distance alone, a directional variable gained up to 32 AIC without any bias, against nothing for the same variable as a symmetric (linear) surface: compare directional variables within models that include symmetric ones. Treat a directional effect as suggestive, as the flow term.

The AIC counts the MLPE parameters, the transformation and shape of each selected variable, the relative weights of the symmetric variables and the strength of each directional one, the maximum resistance per km (if a symmetric variable uses it), and the flow rate (if the model has a flow term). In addition to the outputs described above, SAMC runs produce:

| File Name                                    | Description                                                                                         |
|----------------------------------------------|-----------------------------------------------------------------------------------------------------|
| output.Model-Best.CFPTMatrix.tsv             | Conditional first passage times among sites (row = origin, column = destination); not symmetric     |
| output.Model-Best.TransitionEdges.tsv        | Each reach's resistance per km, and the probabilities of moving downstream and upstream inside it (set by the flow term and the directional variables; the mean over the reach's inner points) |
| output.Model-Best.streamsByTransition.pdf    | Maps of the resistance per km and of the probability of moving downstream                           |
| output.adjacencyMatrix.tsv                   | Reach adjacency (1 = column reach is downstream of row reach; -1 = upstream)                        |
| output.graphOrigin.pdf, graphDirectionality.pdf | The inferred outlet, and the flow direction of each reach                                        |
| output.upstreamChanges.tsv, .pdf             | Share of upstream steps on which each variable rises, stays the same, or falls                      |
| output.flowProfile.tsv                       | AIC of flow alone at each rate tried when fitting it, in both directions (rate 0 = distance alone)  |

(and the same for `Model-Average`). The Hall of Fame includes `$var_asym` (1 = directional), `max_resistance` and `flow` (the rate; 0 = no flow term) columns. `Null-Model.tsv` includes two SAMC reference models: `samc_distance`, distance alone (resistance 1 per km everywhere, i.e. no landscape or flow effect), and `samc_flow`, flow alone (the same plus the flow term, with its rate fitted and given in the `flow` column). The Hall of Fame reports each model's AIC difference from them, `delta_aic_distance` and `delta_aic_flow` (positive = the model fits better, as for `delta_aic_null`), to judge whether the variables explain genetic distances beyond distance and flow alone.

If the downstream reach of the outlet is not in the input network (e.g. it was clipped), the reaches meeting at the outlet are linked to each other directly, with a warning; including it is preferable. For example, using the bundled dataset (see [Example Dataset](#example)):

```
runResistnet.py \
    -s ./src/resistnet/data/nmt.gpkg \
    -c ./src/resistnet/data/nmt.pointCoords.txt \
    -g ./src/resistnet/data/nmt.popGenDistMat.txt \
    -V ./src/resistnet/data/selected_vars.txt \
    --model samc --sizes ./src/resistnet/data/nmt.popSizes.txt \
    -i 50 -r 4 -t 4 --seed 1234 -o nmt_samc
```

In this short run, the best SAMC model is stream gradient (`sgr_dk_rav`; AIC -412.1), better than the reference model of flow alone (-0.100 per km, the limit, i.e. gene flow biased downstream; -402.8) and SAMC distance alone (-387.9). A longer run (600 iterations x 8 chains) finds degree of regulation (`dor_pc_pva`, inverse monomolecular, resistance 1-14.6 per km) without a flow term (AIC -424.0), less good than the standard model's best (-452.3 in the same search; see below). The two models fit the same genetic distances with the same MLPE, so their AICs can be compared directly.

### The coalescent model <a name="coalescent"></a>

With `--model coalescent`, the genetic distances are predicted from mean coalescence times (computed by `resistnet.coalescent`), as in [Lundgren & Ralph (2019)](https://doi.org/10.1111/1755-0998.13035) ("Are populations like a circuit? Comparing isolation by resistance to a new coalescent-based method"): two lineages, one sampled at each site, move back in time among the demes of a graph until they meet and coalesce. Their mean coalescence time C solves a linear system (their equation 7) given the lineages' movement rates (which can differ between the two directions of an edge) and the coalescence rates of the demes. Resistance distance (the standard model) is the special case of this model when movement is symmetric and the landscape regular; with biased gene flow they differ, and resistance-based inference can be misled.

It is not a separate model so much as a third distance: the resistance surface, search and MLPE are those of the other two, and only the step from the surface to distances between sites differs (path sums for the standard model, passage times for SAMC, coalescence times here).

On the river, ResistNet uses:

* a lattice of the river with points at confluences, tips, the outlet and the sites, and about `--coal_cell_km` apart in between (default 5 km), whatever the reaches' boundaries (the coalescence times need a system the size of the number of pairs of points, so the points are kept few);
* movement rates from the standard model's resistance per km (ResistanceGA's surface): the rate of a lineage at point x moving to its neighbour y is the link's conductance (1 / the reaches' resistances per km in series over the river it covers), divided by the length of river around x, a finite-volume version of a diffusion along the river, so that results don't depend on the lattice's spacing;
* coalescence rates 1 / (density x length of river around each point), the population living there (`--coal_density`, default 1000 per km: on the example data, fits do not change from 100 per km up). The density is a hyperparameter and is not searched, but `--coal_prefit` fits it before the search: flow alone (the flow term with its rate refitted, as `coal_flow`) is profiled over a log grid half a decade apart (`--coal_density_range`, default 10 to 10<sup>6</sup> per km) and refined around the best, with distance alone beside it (`densityProfile.tsv`). The best density is then fixed in the search and counted as one parameter in every coalescent model's AIC, the reference models `coal_distance` and `coal_flow` included. A best density at either end of the grid is reported as at the limit, with the AIC gained over the last half decade. With gene flow biased along the river the density matters, because the size of the flow rate depends on it. On individual-based simulations (RangeShifter, Black River network) biased downstream by 0.03 per km, flow alone fitted 84 AIC better at the pre-fitted density (252 per km) than at the default, its rate moved from -0.019 to -0.024, and a spurious variable that the search added at the default gained 136 AIC there and 20 at the pre-fitted density. With a bias of 0.01 per km, the pre-fitted density (255) gave flow alone with a rate of -0.0092, the truth being -0.01. Without bias, the profile was flat from about 300 per km up;
* the flow term of the SAMC model, multiplying each move by exp(-rate x km moved upstream). The lineages move back in time, so **a negative rate means gene flow biased downstream**;
* linearised F<sub>ST</sub> between sites from the coalescence times (Slatkin 1991), (C<sub>ij</sub> - C<sub>w</sub>) / C<sub>w</sub>, with C<sub>w</sub> the mean of the two within-site times, fitted with MLPE as the other models, so that their AICs can be compared.

The variables, transformations, weights and maximum resistance per km are searched as for the standard model, together with the flow term (as for SAMC). The Hall of Fame, model averaging and outputs are as for SAMC, with `Model-Best.CoalescenceMatrix.tsv` (the predicted linearised F<sub>ST</sub>) instead of the passage times, and the reference models `coal_distance` (resistance 1 per km) and `coal_flow` (the same plus the flow term) in `Null-Model.tsv`. The interactive report does not cover this model yet.

Checks: Lundgren & Ralph's own R code gives the same coalescence times (to 1e-12; see `tests/resistnet/reference/README.md`); the coalescence times equal msprime's own numerical mean coalescence times (to its tolerance); with symmetric movement and high gene flow, the model fits the example data as the standard model's distance alone; and fitted to linearised F<sub>ST</sub> computed exactly from an independent simulation code (a stepping-stone model on a 10 km lattice of the example network or of the SMB Black River network, gene flow biased by -0.05 to +0.05 per km), it reproduces the truth (correlation 1 on the truth's own lattice; 0.99995 with the defaults), finds no direction without bias, and recovers the bias's sign and size (rate = -bias / 2) at every value. On the example data, flow alone gives -0.020 per km (gene flow biased downstream; AIC -419.8, against -386.7 for distance alone), and the best model's surface fits about as well without its flow term (AIC -391.5) as it does as the standard model's resistance distance (-385.5): what this distance adds is the flow term. A caveat for any directional model: variation in population density or movement along the river that the model does not represent can look like a direction (in the SMB White River, the rate's sign reversed once temperature, which rises downstream, was in the model), and AIC gains of a few units are weak evidence for one (see [Reading the flow rate](#samc)).

### Interactive report <a name="html_report"></a>

Every run also writes an interactive HTML report, `DIR/NAME/NAME.report.html` (for `-o DIR/NAME`), with Plotly figures of each model's results: for the standard model, the stepwise selection's model (see [Variable selection](#selection)); the TPE search's best model and reference models, the Hall of Fame, the variables' importance (and, for the standard model, distance's share of the best model's resistance per km), the best model's response to each variable (as ResistanceGA's `Plot.trans`, with the network's reaches marked), the fit to the genetic distances (hover for each pair of sites), and a map of the network coloured by the selected, model-averaged or best model's resistances per km (on a log scale; or, for SAMC, the probabilities of moving downstream and upstream), with the sampling sites; and, with `--model all` or `--model both`, the comparison of the models. The report works offline (one file, about 5 MB), and is built only from the run's output files, so it can be rebuilt (e.g. after editing them) with:

```
reportResistnet.py -o DIR/NAME
```

Each figure's data is in one of the run's tables (e.g. `*.pairwise.tsv`, `*.HallOfFame.tsv`, `*.TransitionEdges.tsv`).

### Comparing the two models <a name="compare"></a>

With `--model all`, `ResistNet` fits the standard model, the SAMC model and the coalescent model (`--model both`: the first two), each with its own search, Hall of Fame, model averaging and outputs (in `DIR/NAME/resistance/`, `DIR/NAME/samc/` and `DIR/NAME/coalescent/`), and then ranks the models of all of them, with the reference models, by AIC. They are fitted with the same MLPE to the same genetic distances, so their AICs are comparable; this is checked (the null and distance-only models must be identical). Each model keeps its own model average: averaging across model types is not done, since their distances measure different things (path resistance, passage time, coalescence time). The joint Akaike weights and variable importance below are a ranking device; differences of a few tens of AIC can be noise (pairwise MLPE overstates the evidence; see [Reading the flow rate](#samc)). These outputs are written to `DIR/NAME/`:

| File Name                    | Description                                                                                                                                                                                              |
|------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| NAME.modelComparison.tsv     | Every Hall of Fame model of both (each once) and the reference models, ranked by AIC: family, model, number of parameters (k), log-likelihood, AIC, difference from the best, and Akaike weight over all of them |
| NAME.familySummary.tsv       | For each family (resistance, samc, reference): its best model, that model's AIC and difference from the best, and the family's summed Akaike weight                                                     |
| NAME.jointImportance.tsv     | Relative importance of each variable over both families (the summed Akaike weight of the models that include it), and the part of it from each family's models                                         |
| NAME.modelComparison.pdf     | The ranking as AIC differences from the best model, coloured by family, with each family's summed Akaike weight                                                                                        |
| NAME.jointImportance.pdf     | The joint importance of each variable, split by family                                                                                                                                                  |
| NAME.bestFits.pdf            | The genetic distances against river distance (isolation by distance) and against each family's best model, side by side                                                                               |

For example, adding `--model both` to the command in the [Example Dataset](#example) section gives `nmt/resistance/`, `nmt/samc/` and:

```
family      best_model                                                           best_aic   delta_aic  akaike_weight
resistance  dor_pc_pva (inverse monomolecular, shape 1); resistance 1-145 per km     -451.49    0.00       1.00
samc        sgr_dk_rav (reverse-inverse monomolecular, shape 1)                  -412.06    39.44      1.6e-09
reference   SAMC flow alone (-0.100/km)                                          -402.76    48.73      1.3e-11
```

This short run ranks the standard model first. With 600 iterations x 8 chains (seed 1234), the standard model's best is elevation with degree of regulation (resistance 1-995 per km; AIC -452.3; degree of regulation alone is 0.8 behind), and SAMC's best is degree of regulation without flow (-424.0), 28 AIC worse. Compare the two models only after runs long enough for both searches to settle. AIC ranks fits, not mechanisms (path resistance vs a walker's passage time), and near-ties of a few AIC units should not be over-read, since the parameter counts for the maximum resistance and flow are conventions.


## Tutorials <a name="tutorials"></a>

### Example Dataset <a name="example"></a>

The bundled example dataset (`src/resistnet/data/nmt.*`) is from the Neosho madtom (*Noturus placidus*), a small catfish endemic to the Neosho River Basin (Kansas, Oklahoma and Missouri, USA), from [Zbinden et al. (2025)](https://doi.org/10.1016/j.gecco.2025.e03783):

* `nmt.gpkg`: 176 [HydroRIVERS](https://www.hydrosheds.org/products/hydrorivers) reaches with all [HydroATLAS](https://www.hydrosheds.org/hydroatlas) covariates (Lehner & Grill 2013; Linke et al. 2019). HydroATLAS is licensed under CC-BY 4.0, and HydroRIVERS under the [HydroSHEDS license agreement](https://www.hydrosheds.org/products/hydrorivers); both require attribution. `nmt.network` is the same network, pre-built for `-n`.
* `nmt.pointCoords.txt`: the 14 sampling sites.
* `nmt.popGenDistMat.txt`: pairwise linearised F<sub>ST</sub> among the sites (from the study's SNPs, with `autoStreamTree`; see [Genetic distance matrix](#gen)).
* `nmt.popSizes.txt`: a placeholder table of effective population sizes for `--sizes` (100 for every site, as the default `--ne`).
* `selected_vars.txt`: five covariates: runoff (`run_mm_cyr`), air temperature (`tmp_dc_cyr`), stream gradient (`sgr_dk_rav`), elevation (`ele_mt_cav`) and degree of regulation (`dor_pc_pva`, the effect of dams on flow).

Zbinden et al. (2025) found that dams constrain dispersal among Neosho madtom populations. In this example, the best model is degree of regulation (`dor_pc_pva`), which fits far better than distance alone. Note that HydroATLAS's degree of regulation reflects the storage of large reservoirs: here it mainly marks the upper Neosho and the Spring River, whose sites are cut off from the others by lowhead dams near Emporia and by Grand Lake, neither of which is among the bundled covariates. You can very quickly test out if your installation is running, and explore what the outputs look like or profile runtimes, with a short run:

```
runResistnet.py \
    -s ./src/resistnet/data/nmt.gpkg \
    -c ./src/resistnet/data/nmt.pointCoords.txt \
    -g ./src/resistnet/data/nmt.popGenDistMat.txt \
    -V ./src/resistnet/data/selected_vars.txt \
    -i 50 -r 4 -t 4 --seed 1234 -o nmt
```

To fit the SAMC model as well and compare the two, add `--model both` (see [Comparing the two models](#compare)). The outputs of the command with `--model both` are in `src/resistnet/data/example_output` (`resistance/`, `samc/`, and the comparison tables). Note that this example is not necessarily exhaustive (real runs will likely need many more iterations and chains), so you can try playing around with the running parameters, as well as the covariates included (specified in the `selected_vars.txt` file; the network contains all of the HydroATLAS covariates).

> Zbinden, Z. D., Chafin, T. K., Tiemann, J. S., Edds, D. R., Martin, B. T., Hofmeier, J., Douglas, M. E., & Douglas, M. R. (2025). Historic and contemporary selection define conservation units for a short-range endemic within an anthropogenically-altered riverscape. *Global Ecology and Conservation*, 62, e03783. https://doi.org/10.1016/j.gecco.2025.e03783


### Utility Scripts <a name="scripts"></a>

The primary functions of `ResistNet` are accessed via the command-line interface `runResistnet.py`. However, there are also four other utilities that are installed alongside `runResistnet.py` (whether installing via conda or pip, or found directly in the `scripts/` directory of the GitHub repository): `simResistnet.py`, `ensembleResistnet.py`, `predictResistnet.py` and `reportResistnet.py` (see [Interactive report](#html_report)). 

#### Simulating datasets with simResistnet.py

As with `runResistnet.py`, `simResistnet.py` has a command-line interface and help menu which can be accessed by calling the script with `-h`:

```
simResistnet.py

Author: Tyler Chafin
Description: Simulate data on a given network

Arguments:
    -n, --network: Input network (pickle'd networkx output)
    -i, --in: Table giving variables to use to generate resistnet input
    -r, --reps: Number of replicates
    -s, --samples: Number of random nodes to sample
    -l, --len_col: Edge length attribute (def=LENGTH_KM)
    -c, --id_col: Reach ID attribute (def=EDGE_ID)
    -o, --out: Output file name (default=sim)
    -z, --seed: Random seed (optional)
    --max_resistance: Maximum resistance: per km (standard model; each
        reach's resistance is 1 + (K - 1) x composite per km, times its
        length) or of the composite (SAMC) (default=100)

SAMC (directional) simulations:
    --samc: Simulate conditional first passage times (mean of the two
        directions) under a SAMC model, instead of effective resistances;
        the input table may have an ASYM column (1 = directional, with
        strength WEIGHT x 0.1 per km, as when fitting with the default
        --max_flow)
    --ne: Effective population size at every site (default=100)
    --flow: Flow rate per km (positive = moving upstream harder;
        default=0, no flow term)
    --infer_origin: Next downstream reach attribute (def=NEXT_DOWN)
```

Simulations require a compressed input network (i.e., as output by `runResistnet.py` or `autoStreamTree`), and a specifications file which should be tab-delimited and provide some covariates you would like to simulate effective resistances with, along with their weights, transformations, and shapes (using the same codes as in the Hall of Fame). An optional `AGG` column gives the method used to aggregate each variable across reaches sharing an ID (default ARITH, as in `runResistnet.py`). Resistances are computed in exactly the same way as when fitting models with `runResistnet.py`, so simulated models can be recovered using the same settings: per km, with the maximum resistance per km set by `--max_resistance` (default 100). An example can be found in `src/resistnet/data/simparams.tsv`:
```
VAR     WEIGHT  TRANSFORM       SHAPE
dor_pc_pva      1.0     7       1
```

In this example, the resistance of each reach comes from its degree of regulation (`dor_pc_pva`) with an inverse monomolecular transformation (shape 1), the best model for the example dataset. The pairwise resistance matrix is then normalised between 0 and 1.

You can specify the number of samples with `-s/--samples`, which determines the number of "populations" samples (as random nodes in the graph), as well as the number of replicated datasets to produce, using `-r/--reps`. For example, to simulate 10 datasets, each with 50 random samples and the above specifications:

```
simResistnet.py -n src/resistnet/data/nmt.network -c HYRIV_ID -s 50 -r 10 -o sim -i src/resistnet/data/simparams.tsv
```

This will produce a number of outputs named `*.ResistanceMatrix.tsv` and `*.coords`, which can be supplied directly as inputs to `runResistnet.py` via `-g` and `-c` (with the same network and `--reachid_col`), for example to test if `ResistNet` model optimisation can recover the specified model in your network, given different sample sizes.

With `--samc`, the distances are instead the conditional first passage times of a SAMC model (see [Directional models](#samc)), the two directions combined as when fitting, and rescaled to 0-1; the passage times themselves (row = origin, column = destination) are written to `*.CFPTMatrix.tsv`. `--max_resistance`, `--flow`, `--ne` and `--cell_km` set the maximum resistance per km, the flow rate (per km), the effective population size at every site and the lattice's distance between states. With no variables (a header line only), the resistance is 1 per km, so e.g. `--flow 0.05` simulates flow alone. For example:

```
simResistnet.py -n src/resistnet/data/nmt.network -c HYRIV_ID -s 20 -r 10 \
    -o samc_sim -i spec.tsv --samc --max_resistance 50 --flow -0.05
```

The movement weights and passage times are computed exactly as when fitting SAMC models, so simulated models can be recovered with `runResistnet.py --samc` (with the same `--ne` and `--cell_km`). These simulations are SAMC's own model, so they test the search, not whether SAMC describes gene flow (see [Directional models](#samc)).

Note that because samples are random nodes, the network used for simulations should have a unique ID for every reach (such as `HYRIV_ID` in HydroRIVERS). If IDs are shared by several reaches (e.g., the `EDGE_ID` segments in `autoStreamTree` outputs, which are defined between the original sampling sites), new samples can fall within these segments, which cannot be represented. If the network has several unconnected parts (e.g. other basins in the reach layer, as in `nmt.network`), samples are drawn from the largest. 

#### Model-averaging across runs with ensembleResistnet.py

`runResistnet.py` by default performs model-averaging within runs, but if you want to consider outputs across replicate runs (or for example, the top or 'best' model from a series of independent runs), you can use the utility `ensembleResistnet.py`, which has the following options:

```
ensembleResistnet.py

Utility for model-averaging across ResistNet outputs

Arguments:
-s, --shp: Path to shapefile
-n, --network: Input network
-i, --in: Directory containing resistnet outputs (searched with its
          subdirectories)
-L, --list: Optional comma-separated prefixes (no spaces)
-C, --coords: Optional static coordinates file
--model: Only use runs of this model (resistance or samc), i.e. outputs
         in {out}/{model}/ directories

Optional Arguments:
-t, --procs: Number of parallel processors
--seed: RNG seed
-a, --awsum: Cumulative Akaike weight threshold [default=0.95]
--only_keep: Only retain models where column 'keep'=True
--only_best: Only retain best model from each input
--split_samples: Treat all samples as unique
-X, --noPlot: Turn off plotting
-m, --max_keep: Maximum models to keep (default = all models)
-l, --len_col: Edge length attribute (def=LENGTH_KM)
-c, --id_col: Reach ID attribute (def=HYRIV_ID)
-o, --out: Output file prefix (default=ensemble)
--report_all: Plot full outputs for all retained models
-V, --varfile: Optional file with variables provided like so:
          var1   <Optional aggregator function>
          var2   <Optional aggregator function>
          ...

SAMC runs (detected from their Hall of Fame columns):
--sizes: Effective population sizes (tsv: sample, size)
--ne: Effective population size for all sites without
      --sizes [default=100]
```

Most arguments are used in the same way as their equivalents in `runResistnet.py`, but one difference is in how a group of replicate run outputs are passed. Runs are found in the directory given and its subdirectories (e.g. the `DIR/NAME/{model}/` directories of `runResistnet.py`), and `--model resistance` or `--model samc` uses only the runs of that model. Runs of the SAMC model are recognised from their Hall of Fame columns and averaged as a SAMC model (with `--sizes` or `--ne` as for `runResistnet.py`), giving model-averaged passage times and transition probabilities; standard and SAMC runs can't be mixed in one ensemble. Standard runs of earlier versions (resistances per reach, with no `max_resistance` column) are no longer supported. The simplest way is to provide the path to an output directory, where outputs are named like `{prefix}_{rep}.*`. Only the `$prefix.HallOfFame.tsv` files are read. Example outputs, from 10 short runs of the example dataset with different seeds, can be found in `src/resistnet/data/nmt_ensemble/replicates`:
```
nmt_1.HallOfFame.tsv
nmt_10.HallOfFame.tsv
nmt_2.HallOfFame.tsv
...
...
```

Creating a model-average across the 10 replicate analyses in this directory can be done like so:

```
ensembleResistnet.py \
    -n src/resistnet/data/nmt.network \
    -i src/resistnet/data/nmt_ensemble/replicates \
    -c HYRIV_ID -C src/resistnet/data/nmt.pointCoords.txt \
    -o ensemble -t 4
```

To instead create a model-average of only the best models sampled in each run, you can add the `--only_best` argument:

```
ensembleResistnet.py \
    -n src/resistnet/data/nmt.network \
    -i src/resistnet/data/nmt_ensemble/replicates \
    -c HYRIV_ID -C src/resistnet/data/nmt.pointCoords.txt \
    -o ensemble -t 4 --only_best
```

#### Applying a model to another network with predictResistnet.py

Each run writes `$out.modelSpec.json`, giving every Hall of Fame model (best first) together with the constants needed to compute it again: for each variable, its range in the network the model was fitted to (used for the 0-10 rescaling), its transformation and shape, its range after transformation, and its weight; and the maximum resistance per km (standard models; models of earlier versions, per reach, are no longer supported; for SAMC models, also the flow rate and the lattice's `cell_km`; SAMC models of earlier versions, which moved between reaches, are no longer supported). `predictResistnet.py` applies one of these models to the reaches of another network, e.g. another watershed:

```
predictResistnet.py -s other_watershed.shp -m out/resistance/out.modelSpec.json -o other
```

The stepwise selection's model (see [Variable selection](#selection)) is written in the same format, as `$out.selected.modelSpec.json`, and is applied the same way (`-m out/resistance/out.selected.modelSpec.json`).

Because every rescaling uses the fitted network's ranges, a reach with the same values as a reach of the fitted network gets the same result. Values outside those ranges are clamped to them (with a warning giving the share of reaches affected for each variable), so predictions far outside the fitted network's conditions are flat rather than extrapolated. The variables' combined value is a weighted mean of their clamped values, so it is always within range. If most reaches are affected, the predicted values barely differ from each other. Variables whose ranges are tied to position in the watershed (e.g. `DIST_DN_KM`, the distance to the sea) rarely overlap between watersheds, so models using them transfer poorly; the SAMC flow rate is per km and transfers as it is. Models are applied reach by reach: if the fitted network merged reaches into longer segments (e.g. the `EDGE_ID` segments of `autoStreamTree` outputs), their values were aggregated over those segments.

For a standard model, the output (`other.predicted.tsv`, and `other.predicted.gpkg` with the reaches) gives each reach's resistance per km (`resistance`, from 1 to the model's maximum resistance per km) and, if the reaches have `--length_col`, that times the reach's length (`reach_resistance`, which is what sums along paths). A SAMC model gives the same (its resistance per km is the standard model's) and the probability of moving downstream inside each reach (`p_downstream`: from a state whose two neighbours are on the reach, so it depends only on the flow term and the reach's link length, `--length_col` / its number of `cell_km` pieces; NA for reaches of one piece), unless the model has directional variables: their effects depend on the neighbouring reaches' values, which a reach layer does not connect, so `p_downstream` is not given and `resistance` is that of the symmetric variables. `-n` selects a model by its rank (default: the best).

### Integration Into Workflows <a name="workflows"></a>

All utilities from `ResistNet` are intended to be easy to run as a sequential pipeline. An example of building these into a [`SnakeMake`](https://snakemake.github.io) workflow can be found in the [Open Science Framework](https://osf.io/4uxfj/) repository (doi: 10.17605/OSF.IO/4UXFJ).

For example, in the `run_validation.smk` file, you can find everything needed to perform simulations of varying sampling sizes across a number of specified models, across 3 example networks. 

For further examples on incorporating `ResistNet` with feature engineering (via robust PCA) and feature selection (via random forests), see the [Open Science Framework repository](https://osf.io/9zsf7/) for an upcoming paper (to be posted soon!)
## Contributing <a name="contrib"></a>

We welcome contributions in all forms, be that reporting bugs, requesting/ discussing new features, or pull requests! Please see below for some general guidelines, and please help to maintain a helpful and inclusive dialogue by following the [Contributer Covenant Code of Conduct](https://www.contributor-covenant.org/version/1/4/code-of-conduct/).

### Reporting Issues <a name="report"></a>

If you encounter a bug or any other issue, please use the [GitHub Issues](https://github.com/tkchafin/resistnet/issues) page, after first checking that someone else hasn't already reporting the same problem!

When describing your issue, please be detailed, and include any relevant system details, as well as the full command-line prompt you used, as well as any necessary data files to replicate the problem. 

You can also use this page to post any feature requests you might have. 

### Making changes <a name="changes"></a>

If you would like to make any changes or add features to `ResistNet` (always welcome!), the procedure is simple:

1. Fork the repository
2. Make changes 
3. Submit a pull request 

Note that we use `flake8` to enforce readable styling, and also have a set of integrated unit tests which will be run on submitting the pull request (see below section on continuous integration).

### Unit Tests and CI <a name="testci"></a>

We use [`flake8`](https://flake8.pycqa.org/en/latest/) to ensure that all code contributions follow a readable style, and a set of unit tests in [`pytest`](https://docs.pytest.org/en/7.4.x/) to ensure that the basic functionality of `ResistNet` is maintained before merging any changes.

Both of these are run automatically via `GitHub Actions` when you submit a pull request to the repository. If you would like to first run these locally, you can do so on the command-line, after installing both tools with conda/ mamba:

```
mamba install flake8 pytest
```

To run `flake8` linting:

```
cd resistnet
flake8 src/*.py
```

And to run the unit tests:

```
cd resistnet
pytest tests/
```

Note that these tests are NOT comprehensive! We currently have a test coverage of ~85%, and welcome any contributions to make the testing framework more robust! 
