import sys
import argparse


class parseArgs:
    def __init__(self):
        parser = argparse.ArgumentParser(
            description=(
                'Optimise resistance networks using Tree-structured Parzen '
                'Estimators (TPE)'
            ),
            formatter_class=argparse.ArgumentDefaultsHelpFormatter
        )

        # Input options
        parser.add_argument(
            '-g', '--inmat', type=str,
            help='Input distance matrix (usually genetic distances)'
        )
        parser.add_argument(
            '-s', '--shapefile', type=str,
            help='Path to shapefile, geodatabase, or GPKG file'
        )
        parser.add_argument(
            '-c', '--coords', type=str,
            help='Input tsv containing sample coordinates'
        )
        parser.add_argument(
            '-n', '--network', type=str,
            help='Pre-formatted pickled network file'
        )

        # Genetic distances from a VCF (with autoStreamTree), instead of -g
        parser.add_argument(
            '--vcf', type=str,
            help=(
                'VCF of the individuals, to compute the genetic distances '
                'among sites with autoStreamTree (instead of -g; needs '
                '--popmap)'
            )
        )
        parser.add_argument(
            '--popmap', type=str,
            help=(
                'With --vcf: tsv of individual and site (the site labels '
                'of -c) on each line'
            )
        )
        parser.add_argument(
            '--gendist', type=str, default='LINFST',
            choices=['LINFST', 'FST', 'JOST', 'HARMD', 'CHORD', 'PDIST'],
            help=(
                "With --vcf: genetic distance (autoStreamTree's -d/--dist): "
                "LINFST = FST / (1 - FST), FST (Weir & Cockerham's theta), "
                "JOST (Jost's D), HARMD (harmonic mean of Jost's D over "
                "loci), CHORD (Cavalli-Sforza & Edwards), PDIST (mean "
                "p-distance between individuals)"
            )
        )
        parser.add_argument(
            '--concat', type=str, default='none',
            choices=['none', 'loc', 'all'],
            help=(
                "With --vcf: combine SNPs (autoStreamTree's -C/--concat): "
                "none (each SNP a locus), loc (the SNPs of each CHROM joined "
                "into one locus, e.g. RAD loci), or all"
            )
        )
        # SNP filtering of --vcf (SNPio) before distances and per-locus terms
        parser.add_argument(
            '--max_missing_ind', type=float, default=0.9,
            help='With --vcf: drop individuals missing more than this '
                 'proportion of the SNPs (1: off)'
        )
        parser.add_argument(
            '--max_missing_locus', type=float, default=0.8,
            help='With --vcf: drop SNPs missing in more than this proportion '
                 'of the individuals (1: off)'
        )
        parser.add_argument(
            '--max_missing_pop', type=float, default=1.0,
            help='With --vcf: drop SNPs missing in more than this proportion '
                 'of the individuals of any site (1: off)'
        )
        parser.add_argument(
            '--min_mac', type=int, default=2,
            help='With --vcf: drop SNPs with a minor allele count below this '
                 '(2: singletons; 0: off)'
        )
        parser.add_argument(
            '--min_maf', type=float, default=0.0,
            help='With --vcf: drop SNPs with a minor allele frequency below '
                 'this (0: off; filtering that discards data costs power, '
                 'see README)'
        )
        parser.add_argument(
            '--no_filter', action='store_true',
            help='With --vcf: use the VCF as it is (no SNPio filtering)'
        )

        # General options
        parser.add_argument(
            '--seed', type=int,
            help='Random number seed'
        )
        parser.add_argument(
            '--reachid_col', type=str, default='HYRIV_ID',
            help='Reach ID in geodatabase'
        )
        parser.add_argument(
            '--length_col', type=str, default='LENGTH_KM',
            help='Length attribute in geodatabase'
        )
        parser.add_argument(
            '-t', '--procs', type=int, default=1,
            help='Number of parallel processors'
        )
        parser.add_argument(
            '-o', '--out', type=str, default='output',
            help=(
                'Output directory and prefix: -o DIR/NAME writes each '
                "model's outputs to DIR/NAME/{model}/NAME.* (and, with "
                '--model all or both, the comparison to DIR/NAME/NAME.*)'
            )
        )
        parser.add_argument(
            '-O', '--output_driver', type=str, choices=['SHP', 'GPKG', 'GDB'],
            default='GPKG',
            help='Output driver for annotated geodataframe'
        )

        # Univariate parameter settings
        parser.add_argument(
            '--gridSearch', action='store_true',
            help='Run grid-search to find fixed transformations'
        )
        parser.add_argument(
            '--transFile', type=str,
            help='Read fixed transformations from file'
        )

        # Model optimization/selection options
        parser.add_argument(
            '-v', '--vars', type=str, required=False,
            help='Comma-separated list of variables to use'
        )
        parser.add_argument(
            '-V', '--varfile', type=str, required=False,
            help=(
                'Optional file with variables provided as: '
                'var \\t <Optional aggregator function>'
            )
        )
        parser.add_argument(
            '-F', '--nfail', type=int, default=None, required=False,
            help=(
                'Number of iterations without improvement to stop (counted '
                'after the --nstart random start-up iterations). Default: '
                'off (run all --max_iter iterations)'
            )
        )
        parser.add_argument(
            '-i', '--max_iter', type=int, default=2000, required=False,
            help='Maximum number of iterations (one model per chain each)'
        )
        parser.add_argument(
            '-r', '--reps', type=int, default=10, required=False,
            help='Number of independent TPE chains'
        )
        parser.add_argument(
            '-P', '--pweight', type=float, default=0.7, required=False,
            help='TPE prior weight'
        )
        parser.add_argument(
            '-S', '--nstart', type=int, default=20, required=False,
            help='Initial random evaluations per chain'
        )
        parser.add_argument(
            '-C', '--ncand', type=int, default=48, required=False,
            help='TPE expected improvement candidate points'
        )
        parser.add_argument(
            '-G', '--gamma', type=float, default=0.15, required=False,
            help='TPE gamma (0-1; fraction of trials treated as "good")'
        )
        parser.add_argument(
            '-f', '--fitmetric', type=str, choices=['aic', 'loglik', 'r2m',
                                                    'delta'],
            default='aic', required=False,
            help=(
                'Fitness metric used to evaluate models (delta = change in '
                'AIC relative to the null model)'
            )
        )
        parser.add_argument(
            '--fixWeight', action='store_true',
            help='Fix all variable weights at 1.0'
        )
        parser.add_argument(
            '--fixShape', action='store_true',
            help='Turn off variable transformations'
        )
        parser.add_argument(
            '--max_shape', type=int, default=15, required=False,
            help=('Maximum shape parameter (shapes from 1 are searched '
                  'log-uniformly)')
        )
        parser.add_argument(
            '--min_weight', type=float, default=0.0, required=False,
            help='Minimum weight parameter'
        )
        parser.add_argument(
            '--transforms', type=str, default='monotone',
            action=_Given,
            help=('Transformations searched (TPE search, --gridSearch and '
                  'the stepwise selection): monotone (none and the four '
                  'monomolecular forms, as ResistanceGA\'s default '
                  'select.trans "M"; no Ricker humps), all (none '
                  'and the eight Ricker and monomolecular forms, as '
                  'ResistanceGA\'s "A"), or a comma-separated list of codes '
                  '0-8 (see the Hall of Fame)')
        )

        # Variable selection under the network likelihood (resistance model)
        parser.add_argument(
            '--likelihood', type=str,
            choices=['locus', 'reach', 'mlpe'], default=None,
            help=(
                'Resistance model: after the TPE search (scored by MLPE, as '
                "ResistanceGA), select the model's variables stepwise under "
                'a likelihood with the noise structure of a river network '
                '(pairs whose paths share reaches share their drift): locus '
                '(the noise covariance of the pairwise distances, measured '
                'from the per-locus data: --vcf or --locus_components; the '
                'default when they are given), reach (MLPE + reach effect '
                'only; the default with a distance matrix alone), or mlpe '
                "(no selection: the TPE search's models only, as "
                'ResistanceGA)'
            )
        )
        parser.add_argument(
            '--no_hump_rerun', action='store_true',
            help=('Without the Ricker family (e.g. --transforms monotone), '
                  'the selection is followed by a hump check, and where a '
                  'humped form of a variable gains at least --select_thr '
                  'the selection is rerun with the Ricker family added; '
                  'this turns the rerun off (the check is still reported)')
        )
        parser.add_argument(
            '--select_thr', type=float, default=6.0,
            help=('AIC threshold per variable in the stepwise selection: a '
                  'variable must improve the AIC by this much to enter and '
                  'cost this much to leave')
        )
        parser.add_argument(
            '--locus_components', type=str,
            help=("--likelihood locus: autoStreamTree's per-locus FST terms "
                  '(<out>.locusComponents.npz from autoStreamTree '
                  '--locus_components)')
        )

        # Model and SAMC model options
        parser.add_argument(
            '--model', type=str,
            choices=['resistance', 'samc', 'coalescent', 'all', 'both'],
            default=None,
            help=(
                'Model to fit: resistance (sums of reach resistances along '
                'the paths between sites; default), samc (spatial absorbing '
                'Markov chain: conditional first passage times among sites, '
                'allowing directional effects), coalescent (Lundgren & '
                "Ralph's mean coalescence times among sites, allowing "
                'directional effects), all (the three, fitted '
                'separately, then ranked together by AIC), or both '
                '(resistance and samc, fitted separately, then ranked '
                'together)'
            )
        )
        parser.add_argument(
            '--samc', action='store_true',
            help='Same as --model samc'
        )
        parser.add_argument(
            '--sizes', type=str,
            help=(
                'SAMC: tsv with columns sample, size (effective population '
                'sizes; absorption at each site is 1/(2 * size))'
            )
        )
        parser.add_argument(
            '--ne', type=float, default=100,
            help='SAMC: effective population size of every site, if no --sizes'
        )
        parser.add_argument(
            '--infer_origin', type=str, default='NEXT_DOWN',
            help='SAMC: attribute giving the next downstream reach ID'
        )
        parser.add_argument(
            '--max_resist', type=float, default=1000.0,
            help=(
                'Upper limit for the maximum resistance per km (relative to '
                'a minimum of 1), which is optimised (as ResistanceGA\'s '
                'max.cont)'
            )
        )
        parser.add_argument(
            '--fix_resist', type=float,
            help='Fix the maximum resistance instead of optimising it'
        )
        parser.add_argument(
            '--fixAsym', action='store_true',
            help=('SAMC: do not consider directional effects of variables '
                  '(the flow term can still be directional; see --fixFlow)')
        )
        parser.add_argument(
            '--max_flow', type=float, default=None,
            help=(
                'SAMC and coalescent: upper limit for the rate of the flow '
                '(upstream vs downstream) term, per km; also scales SAMC '
                'directional strengths. Default: 15 / the network\'s span '
                '(km from the outlet to the furthest node), so that '
                '2 x rate x span <= 30'
            )
        )
        parser.add_argument(
            '--fixFlow', action='store_true',
            help='SAMC: leave out the flow (upstream vs downstream) term'
        )
        parser.add_argument(
            '--samc_absorption', type=str, choices=['none', 'sites'],
            default='none',
            help=('SAMC: no absorption (passage times are hitting times), '
                  'or absorption 1/(2 Ne) at each site per visit')
        )
        parser.add_argument(
            '--samc_pairs', type=str, choices=['max', 'mean'],
            default='mean',
            help=('SAMC: how the passage times of the two directions '
                  'between two sites are combined')
        )
        parser.add_argument(
            '--coal_cell_km', type=float, default=5.0,
            help=('Coalescent model: distance between neighbouring points '
                  'of its lattice (km)')
        )
        parser.add_argument(
            '--coal_density', type=float, default=1000.0,
            help=('Coalescent model: population per km of river, setting '
                  'the coalescence rates relative to the movement rates')
        )
        parser.add_argument(
            '--coal_prefit', action='store_true',
            help=('Coalescent model: pre-fit the density before the search '
                  '(flow alone profiled over --coal_density_range; the '
                  'best is kept fixed in the search and counted as one '
                  'parameter); replaces --coal_density')
        )
        parser.add_argument(
            '--coal_density_range', type=float, nargs=2,
            default=[10.0, 1e6], metavar=('LO', 'HI'),
            help='Coalescent model: density range of the pre-fit (per km)'
        )
        parser.add_argument(
            '--cell_km', type=float, default=None,
            help=('SAMC: distance between neighbouring states of the '
                  "lattice the walker moves on (km; samc's cell size). "
                  "Default: the network's shortest reach (its native "
                  'resolution), raised if needed to keep the lattice '
                  'within 20000 states')
        )

        # Multi-model inference options
        parser.add_argument(
            '-a', '--awsum', type=float, default=1.0, required=False,
            help='Cumulative Akaike weight threshold'
        )
        parser.add_argument(
            '--use_full', action='store_true',
            help='Use full rather than natural model averaging'
        )
        parser.add_argument(
            '--report_all', action='store_true',
            help='Plot outputs for all retained models'
        )

        # Parse arguments and set as attributes
        args = parser.parse_args()
        for key, value in vars(args).items():
            setattr(self, key, value)

        if self.model is None:
            self.model = "samc" if self.samc else "resistance"
        elif self.samc and self.model != "samc":
            parser.error(f"--samc conflicts with --model {self.model}")
        self.models = {"all": ["resistance", "samc", "coalescent"],
                       "both": ["resistance", "samc"]}.get(
                           self.model, [self.model])
        if self.vcf and self.inmat:
            parser.error("--vcf and -g/--inmat can't both be used")
        if self.vcf and not self.popmap:
            parser.error("--vcf needs --popmap")
        per_locus = bool(self.locus_components or self.vcf)
        if self.likelihood == "locus" and not per_locus:
            parser.error("--likelihood locus needs --vcf (or "
                         "--locus_components)")
        if self.likelihood is None:
            # the default: the measured noise covariance when the per-locus
            # data are there, the reach effect alone otherwise
            self.likelihood = "locus" if per_locus else "reach"
            self.likelihood_default = True
        else:
            self.likelihood_default = False
        for k in ("max_missing_ind", "max_missing_locus", "max_missing_pop"):
            if not 0 <= getattr(self, k) <= 1:
                parser.error(f"--{k} must be between 0 and 1")
        if not 0 <= self.min_maf < 0.5:
            parser.error("--min_maf must be at least 0 and below 0.5")
        if self.min_mac < 0:
            parser.error("--min_mac must be at least 0")
        if self.select_thr < 0:
            parser.error("--select_thr must be at least 0")
        if getattr(self, "transforms_given", False) and self.fixShape:
            parser.error("--transforms has no effect with --fixShape "
                         "(no transformations)")
        self.transform_codes = (None if self.fixShape else
                                transform_codes(self.transforms, parser))
        if self.max_resist <= 1:
            parser.error("--max_resist must be greater than 1")
        if self.fix_resist is not None and self.fix_resist < 1:
            parser.error("--fix_resist must be at least 1")
        # The smallest flow rate searched (samc_network.MIN_FLOW)
        if self.max_flow is not None and self.max_flow <= 0.001:
            parser.error("--max_flow must be greater than 0.001")
        if self.cell_km is not None and self.cell_km <= 0:
            parser.error("--cell_km must be positive")

        # 'delta' refers to the MLPE output column delta_aic_null
        if self.fitmetric == 'delta':
            self.fitmetric = 'delta_aic_null'

        # Set variables based on vars or varfile
        if self.vars:
            self.variables = self.vars.split(',')
        elif self.varfile:
            self.variables = []
            self.agg_opts = {}
            with open(self.varfile, 'r') as file:
                for line in file:
                    fields = line.strip().split('\t')
                    if not fields[0]:
                        continue
                    self.variables.append(fields[0])
                    # Optional aggregator function (default ARITH)
                    self.agg_opts[fields[0]] = (
                        fields[1].strip() if len(fields) > 1 else "ARITH"
                    )
        else:
            print("Error: Either --vars or --varfile must be specified.")
            sys.exit(1)
        if self.vars:
            self.agg_opts = {var: "ARITH" for var in self.variables}


MONOTONE = (0, 5, 6, 7, 8)


class _Given(argparse.Action):
    """Store the value and record that the option was given (the
    default of --transforms applies with --fixShape; a value given is an
    error there)."""

    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, values)
        setattr(namespace, self.dest + "_given", True)


def transform_codes(value, parser=None):
    """
    The transformation codes of --transforms: None for all (0-8), the
    monotone set (none and the four monomolecular forms), or a list of
    codes.
    """
    v = str(value).strip().lower()
    if v == "all":
        return None
    if v == "monotone":
        return MONOTONE
    try:
        codes = sorted({int(x) for x in v.split(",") if x.strip() != ""})
    except ValueError:
        codes = []
    if not codes or any(c < 0 or c > 8 for c in codes):
        msg = ("--transforms must be all, monotone, or a comma-separated "
               "list of codes 0-8")
        if parser is not None:
            parser.error(msg)
        raise ValueError(msg)
    return None if codes == list(range(9)) else tuple(codes)
