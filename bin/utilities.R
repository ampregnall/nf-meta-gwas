box::use(
  dplyr,
  glue
)

#' @export
calc_credset <- function(df,
                         locus_marker_col = locus_marker,
                         effect_col = effect,
                         se_col = std_err,
                         samplesize_col = samplesize,
                         cred_interval = 0.99) {
  df |>
    dplyr::group_by({{ locus_marker_col }}) |>
    dplyr::mutate(log_bf = 0.5 * ({{ effect_col }}^2 / {{ se_col }}^2 - log({{ samplesize_col }}))) |>
    # Subtract the locus maximum before exponentiating. exp(log_bf) overflows to
    # Inf at |Z| of about 38, which would make the posterior probability NaN.
    dplyr::mutate(posterior_prob = exp(log_bf - max(log_bf))) |>
    dplyr::mutate(posterior_prob = posterior_prob / sum(posterior_prob)) |>
    # For output only; this can be Inf for very strong signals
    dplyr::mutate(bf = exp(log_bf)) |>
    dplyr::arrange(dplyr::desc(posterior_prob)) |>
    dplyr::mutate(cum_sum = cumsum(posterior_prob)) |>
    dplyr::group_by({{ locus_marker_col }}) |>
    # Keep the variant that takes the cumulative probability past the threshold;
    # without it, the set covers less than cred_interval.
    dplyr::filter(dplyr::lag(cum_sum, default = 0) < cred_interval) |>
    dplyr::select(-cum_sum, -log_bf) |>
    dplyr::ungroup()
}

#' @export
locus_extract <- function(sumstats_df,
                          sumstats_chr_col = chromosome,
                          sumstats_pos_col = position,
                          locus_df,
                          locus_chr_col = chromosome,
                          locus_pos_col = position,
                          locus_gene_col = gene,
                          locus_size = 1e6) {

  locus_df <- locus_df |>
    dplyr::select(chromosome = {{ locus_chr_col }}, lead_pos = {{ locus_pos_col }}, gene = {{ locus_gene_col }}) |>
    dplyr::distinct(chromosome, lead_pos, .keep_all = TRUE)

  sumstats_df <- sumstats_df |>
    dplyr::rename(chromosome = {{ sumstats_chr_col }}, position = {{ sumstats_pos_col }}) |>
    dplyr::mutate(chromosome = as.numeric(chromosome), position = as.numeric(position)) |>
    dplyr::inner_join(locus_df, by = "chromosome", relationship = "many-to-many") |>
    dplyr::filter(dplyr::between(position, lead_pos - locus_size / 2, lead_pos + locus_size / 2)) |>
    dplyr::collect() |>
    # Without format(), R writes some positions like 2e+07, which breaks locus IDs
    dplyr::mutate(locus_marker = glue::glue(
      "{chromosome}:{format(lead_pos, scientific = FALSE, trim = TRUE)}"
    )) |>
    dplyr::select(locus_marker, chromosome, lead_pos, gene, dplyr::everything())

  return(sumstats_df)
}
