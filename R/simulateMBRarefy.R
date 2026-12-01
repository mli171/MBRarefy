#' Simulate Sequencing Data under Heterogeneous Library Sizes
#'
#' @description
#' Generates sequencing count data for two groups under a factorial
#' simulation design that separately controls biological group effects,
#' group-library size association, and library size dependent underlying
#' diversity.
#'
#' @param A A numeric vector of positive integer sequence frequencies
#'   representing the reference repertoire A.
#' @param Aprime A numeric vector of positive integer sequence frequencies
#'   representing the additional reference repertoire A'.
#' @param N Total sample size. Must be a positive even integer, with
#'   N/2 samples assigned to each group.
#' @param p Proportion of sequence types from A' introduced into the
#'   sampling pool of group B. Must be between 0 and 1. When p = 0,
#'   the two groups share the same underlying repertoire.
#'   Default is 0.
#' @param G Indicator of group-library size association.
#'   G = 0 indicates independent library size distributions in the
#'   two groups, whereas G = 1 introduces a group-library size
#'   association controlled by \code{delta_depth}.
#'   Default is 0.
#' @param D Indicator of library size dependent underlying diversity.
#'   D = 0 allows all underlying sequence types to be accessible,
#'   whereas D = 1 makes sequence accessibility depend on library size
#'   through the function \code{gamma}.
#'   Default is 0.
#' @param Lmin Lower bound of the original library size distribution.
#'   Default is 1000.
#' @param Lmax Upper bound of the original library size distribution.
#'   Default is 100000.
#' @param delta_depth A numeric value in (-1, 1) controlling the
#'   strength and direction of the group-library size association
#'   when G = 1. Positive values tend to produce smaller library
#'   sizes in group A than in group B.
#'   Default is 0.4.
#' @param gamma A function of library size L specifying the expected
#'   proportion of underlying sequence types accessible for sampling.
#'   The function must return a single numeric value in (0, 1]
#'   for each L. If NULL, the default piecewise linear function
#'   on the log10 library size scale described in Details is used.
#'   Ignored when D = 0.
#' @param accessibility_seed Random seed used to generate fixed
#'   type-level accessibility scores for the reference repertoires.
#'   Keeping this seed fixed ensures that the same underlying
#'   accessibility structure is retained across Monte Carlo
#'   replications without resetting the simulation RNG state.
#'   Default is 1234.
#' @param seed Random seed used to generate library sizes and sample
#'   sequence counts. If NULL, the current random number generator
#'   state is used.
#'
#' @details
#' The simulation design consists of three components:
#'
#' \strong{Biological group effect (p):}
#' The underlying repertoire of group A is A, whereas that of group B
#' is constructed by augmenting A with the first
#' \code{floor(p * length(Aprime))} sequence types from A'.
#' When p = 0, the underlying repertoires are identical.
#'
#' \strong{Group-library size association (G):}
#' Original library sizes are generated from a uniform distribution
#' on the log10 scale between log10(Lmin) and log10(Lmax), and rounded
#' to integers. When G = 1, the generated library sizes are sorted
#' and sampled without replacement using weights
#' (1 + delta_depth)/N and (1 - delta_depth)/N for the lower
#' and upper halves, respectively. The first N/2 sampled library
#' sizes are assigned to group A and the remainder to group B.
#'
#' \strong{Library size dependent diversity (D):}
#' Each underlying sequence type is assigned a fixed accessibility
#' score drawn from Uniform(0, 1). Sequence types shared by the
#' two groups retain identical accessibility scores.
#' For a sample with library size L, a sequence type is accessible
#' if its score does not exceed gamma(L).
#' When D = 0, gamma(L) is set to 1 for all samples.
#'
#' The default accessibility function is piecewise linear on the
#' log10 library size scale, with the following interval-specific
#' endpoint values:
#' \describe{
#'   \item{1,000 to 3,000}{0.80 to 0.85}
#'   \item{3,000 to 10,000}{0.95 to 0.98}
#'   \item{10,000 to 30,000}{0.98 to 0.99}
#'   \item{30,000 to 100,000}{1.00 to 1.00}
#' }
#' Internal interval boundaries belong to the interval on their
#' right. Values outside the specified range are held constant
#' at the corresponding outer endpoint.
#'
#' For each sample, reads are sampled without replacement from
#' the empirical read pool corresponding to the accessible
#' sequence types. An error is returned if the accessible pool
#' contains fewer reads than the requested library size.
#'
#' @return
#' A list containing:
#' \describe{
#'   \item{readsList}{A list of observed positive sequence counts
#'     for each simulated sample.}
#'   \item{totalReads}{Original library sizes of the simulated samples.}
#'   \item{group}{Group indicators, with 0 for group A and 1 for
#'     group B.}
#'   \item{N}{Total sample size.}
#'   \item{p}{Biological perturbation parameter.}
#'   \item{G}{Group-library size association indicator.}
#'   \item{D}{Library size dependent diversity indicator.}
#'   \item{delta_depth}{Group-library size association parameter.}
#'   \item{gamma}{Accessibility probabilities evaluated at the
#'     original library sizes of the simulated samples.}
#'   \item{probdiff}{Sampling weight deviation from 1/N,
#'     equal to delta_depth/N when G = 1 and 0 otherwise.}
#'   \item{cor_group_logL}{Pearson correlation between group
#'     membership and log10 library size.}
#'   \item{mean_diff_logL}{Difference in mean log10 library size
#'     between groups B and A.}
#' }
#'
#' @references
#' Li, M. Data-adaptive multi-bin rarefying for alpha diversity
#' association analysis under heterogeneous library sizes.
#'
#' @examples
#' set.seed(123)
#' A <- sample(100:500, 1000, replace = TRUE)
#' Aprime <- sample(100:500, 1000, replace = TRUE)
#'
#' # Null setting without library size confounding
#' dat <- simulateMBRarefy(A, Aprime, N = 20,
#'                       p = 0, G = 0, D = 0, seed = 1)
#'
#' # Null setting with library size confounding
#' dat <- simulateMBRarefy(A, Aprime, N = 20,
#'                       p = 0, G = 1, D = 1, seed = 1)
#'
#' # Alternative setting with library size confounding
#' dat <- simulateMBRarefy(A, Aprime, N = 20,
#'                       p = 0.003, G = 1, D = 1, seed = 1)
#'
#' # User-defined accessibility function
#' mygamma <- function(L) {
#'   pmin(1, pmax(0.8, 0.8 + 0.1 * (log10(L) - 3)))
#' }
#'
#' dat <- simulateMBRarefy(A, Aprime, N = 20,
#'                       p = 0.003, G = 1, D = 1,
#'                       gamma = mygamma, seed = 1)
#'
#' @importFrom stats runif cor
#' @export
simulateMBRarefy <- function(A, Aprime, N, p = 0, G = 0L, D = 0L,
                             Lmin = 1e3, Lmax = 1e5, delta_depth = 0.4,
                             gamma = NULL,
                             accessibility_seed = 1234L, seed = NULL) {

  if (length(p) != 1L || !is.finite(p) || p < 0 || p > 1)
    stop("p must be in [0, 1].")
  if (length(G) != 1L || !G %in% c(0L, 1L))
    stop("G must be 0 or 1.")
  if (length(D) != 1L || !D %in% c(0L, 1L))
    stop("D must be 0 or 1.")
  if (length(delta_depth) != 1L || !is.finite(delta_depth) || abs(delta_depth) >= 1)
    stop("delta_depth must be in (-1, 1).")
  if (!is.null(gamma) && !is.function(gamma))
    stop("gamma must be NULL or a function.")

  N <- as.integer(N)
  nA <- nB <- N %/% 2L

  if (is.null(gamma)) {
    # default simulation set-up used in paper, user can select their own functions
    gamma <- function(L) {
      breaks <- c(1000, 3000, 10000, 30000, 100000)
      values <- list(c(0.80, 0.85), c(0.95, 0.98), c(0.98, 0.99), c(1.00, 1.00))
      vapply(L, function(Li) {
        b <- findInterval(Li, breaks, all.inside = TRUE)
        z <- (log10(Li) - log10(breaks[b])) / (log10(breaks[b + 1L]) - log10(breaks[b]))
        z <- min(max(z, 0), 1)

        values[[b]][1L] + diff(values[[b]]) * z

      }, numeric(1))
    }
  }

  ## Generate fixed type-level accessibility scores
  ## while preserving the external seed state.

  generate_accessibility <- function() {

    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

    if (has_seed) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
    }

    on.exit({
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    })

    set.seed(accessibility_seed)

    list(A = runif(length(A)), Aprime = runif(length(Aprime)))
  }

  U <- generate_accessibility()

  if (!is.null(seed)){set.seed(seed)}


  ## Biological perturbation: B(p) = A union Aprime_p ##

  n_extra <- floor(p * length(Aprime))
  B <- c(A, Aprime[seq_len(n_extra)])

  U_A <- U$A
  U_B <- c(U$A, U$Aprime[seq_len(n_extra)])

  prepare_pool <- function(counts, scores) {
    ord <- order(scores)
    list(score = scores[ord], cumulative_count = cumsum(counts[ord]),
      expanded_pool = rep(seq_along(counts)[ord], times = counts[ord])
    )
  }

  poolA <- prepare_pool(A, U_A)
  poolB <- prepare_pool(B, U_B)


  ## Generate original library sizes ##

  if (G == 0L) {

    ## Independent library sizes in both groups
    LA <- round(10^runif(nA, min = log10(Lmin), max = log10(Lmax)))
    LB <- round(10^runif(nB, min = log10(Lmin), max = log10(Lmax)))
    probdiff <- 0

  } else {

    ## Group-library size association

    L <- sort(round(10^runif(N, min = log10(Lmin), max = log10(Lmax))))

    wlow <- (1 + delta_depth) / N
    whigh <- (1 - delta_depth) / N

    weights <- c(rep(wlow, nA), rep(whigh, nB))
    L <- sample(L, size = N, replace = FALSE, prob = weights)

    LA <- L[seq_len(nA)]
    LB <- L[nA + seq_len(nB)]

    probdiff <- delta_depth / N
  }

  LA <- sort(LA)
  LB <- sort(LB)


  ## Library size dependent ##

  if (D == 1L) {
    gammaA <- vapply(LA, gamma, numeric(1))
    gammaB <- vapply(LB, gamma, numeric(1))
  } else {
    gammaA <- rep(1, nA)
    gammaB <- rep(1, nB)
  }


  ## Sample from accessible sequence types ##

  sample_reads <- function(pool, L, gammaL) {
    ## Accessible types satisfy U_j <= gamma(L)
    n_keep <- findInterval(gammaL, pool$score)
    if (n_keep < 1L){stop("No accessible sequence types.")}
    pool_end <- pool$cumulative_count[n_keep]
    if (pool_end < L) {
      stop("Accessible empirical pool (",
        pool_end,
        ") is smaller than requested library size (",
        L,
        ") at gamma = ",
        signif(gammaL, 5),
        "."
      )
    }

    accessible_pool <- pool$expanded_pool[seq_len(pool_end)]
    sampled_reads <- accessible_pool[sample.int(length(accessible_pool), size = L, replace = FALSE)]
    as.vector(table(sampled_reads))
  }

  readsA <- lapply(seq_len(nA), function(i) {
    sample_reads(pool = poolA, L = LA[i], gammaL = gammaA[i])
  })
  readsB <- lapply(seq_len(nB), function(i) {
    sample_reads(pool = poolB, L = LB[i], gammaL = gammaB[i])
  })

  totalReads <- c(LA, LB)
  group <- c(rep(0L, nA), rep(1L, nB))
  logL <- log10(totalReads)

  list(
    readsList = c(readsA, readsB),
    totalReads = totalReads,
    group = group,
    N = N,
    p = p,
    G = G,
    D = D,
    delta_depth = delta_depth,
    gamma = c(gammaA, gammaB),
    probdiff = probdiff,
    cor_group_logL = cor(group, logL),
    mean_diff_logL = mean(logL[group == 1L]) - mean(logL[group == 0L])
  )
}
