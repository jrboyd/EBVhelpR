#' Load RNAscope summary CSV files
#'
#' Reads RNAscope coexpression summary files from the configured data directory
#' and combines selected assay versions into one data frame.
#'
#' @param data_dir Optional directory containing source summary files. If `NULL`,
#'   the package resolver checks `EBVHELPER_DATA_DIR` and known default paths.
#'
#' @return A data frame with one row per record and a `source` column indicating
#'   the assay source.
.find_and_load_rnascope_summary_files <- function(data_dir = NULL) {
    if (is.null(data_dir)) {
        data_dir <- get_original_cell_data_dir()
    }
    stopifnot(dir.exists(data_dir))

    res_files <- list.files(
        data_dir,
        pattern = "RNA.+csv",
        recursive = TRUE,
        full.names = TRUE
    )

    res_files <- res_files[!grepl("Wide", res_files)]
    res_files <- res_files[!grepl("Object", res_files)]
    # res_files <- res_files[
    #   grepl("RNAScopeIF_Coexpression_2026-02-11", res_files) |
    #     grepl("RNAScope_Coexpression_2026-01-12.csv", res_files)
    # ]
    res_files <- res_files[
        !grepl("Sara", res_files)
    ]

    if (!length(res_files)) {
        stop("No RNAscope summary files found for configured patterns.", call. = FALSE)
    }

    file_rename <- c(
        "RNAScope_Coexpression_2026-01-12.csv" = EBV_ASSAY_TYPES$RNAScope_4plex,
        "RNAScopeIF_Coexpression_2026-02-11.csv" = EBV_ASSAY_TYPES$`RNAScope_3plex+IF`,
        "4PlexRNAScopeCellPelletSingleExpression_2026-01-12.csv" = EBV_ASSAY_TYPES$RNAScope_4plex,
        "RNAScopeIFCellPelletSingleExpression_2026-02-11.csv" = EBV_ASSAY_TYPES$`RNAScope_3plex+IF`
    )
    names(res_files) <- file_rename[basename(res_files)]
    #
    # keep <- !is.na(names(res_files))
    # res_files <- as.list(res_files[keep])

    if (!length(res_files)) {
        stop("No RNAscope files matched known filenames.", call. = FALSE)
    }

    all_dt_l <- .load_csv_list(res_files)

    dplyr::bind_rows(all_dt_l, .id = "assay")
}

#' Harmonize RNAscope summaries with EBV status metadata
#'
#' Loads RNAscope summary data and metadata, maps sample_id identifiers, and appends
#' `EBER_status` annotation.
#'
#' @param data_dir Optional directory containing source summary files. If `NULL`,
#'   the package resolver checks `EBVHELPER_DATA_DIR` and known default paths.
#'
#' @return A data frame with harmonized identifiers and EBV status annotation.
#' @examples
#' \dontrun{
#' rscope_df <- load_rnascope_summary_files()
#' }
#' @export
load_rnascope_summary_files <- function(data_dir = NULL) {
    rscope_dt <- .find_and_load_rnascope_summary_files(data_dir = data_dir)
    meta_df <- load_meta_data()

    # rscope_dt = rscope_dt %>% dplyr::mutate(SampleStripped := sub("(NegCTL)|(PosCTL)", "", SampleNumber))
    rscope_dt = rscope_dt %>%
        dplyr::mutate(sample_id = ifelse(is.na(SampleNumber), Sample, SampleNumber)) %>%
        dplyr::mutate(sample_id = ifelse(is.na(SampleNumber), sample_id, sub("CTEBV", "CTEBV_", sample_id))) %>%
        dplyr::mutate(sample_id = ifelse(is.na(SampleNumber), sample_id, sub("DEB", "D_EB_", sample_id))) %>%
        dplyr::mutate(sample_id = sub("GM185022$", "GM18502", sample_id))


    rscope_dt$probe_control = ""
    # The suffix is stripped from sample_id below so a control stays linked to
    # its sample -- which means grouping by sample_id pools it in (see ?probe_controls).
    rscope_dt = rscope_dt %>% dplyr::mutate(probe_control = ifelse(grepl(.PROBE_NEG_PATTERN, Sample) | grepl(.PROBE_NEG_PATTERN, SampleNumber), "negative_probe", probe_control))
    rscope_dt = rscope_dt %>% dplyr::mutate(probe_control = ifelse(grepl(.PROBE_POS_PATTERN, Sample) | grepl(.PROBE_POS_PATTERN, SampleNumber), "positive_probe", probe_control))
    rscope_dt = rscope_dt %>% dplyr::mutate(sample_id = sub("NegCTL", "", sample_id))  %>% dplyr::mutate(sample_id = sub("PosCTL", "", sample_id))

    setdiff(rscope_dt$sample_id, meta_df$sample_id)
    setdiff(meta_df$sample_id, rscope_dt$sample_id)

    rscope_dt <- merge(rscope_dt, meta_df, all.x = TRUE, by = "sample_id")
    rscope_dt <- dplyr::mutate(
        rscope_dt,
        EBER_status = ifelse(is.na(.data$EBER_status), "need info", .data$EBER_status)
    )

    if (!"project_name" %in% colnames(rscope_dt)) {
        rscope_dt$project_name <- assay_to_project_name[rscope_dt$assay]
    }

    .warn_probe_controls(rscope_dt, "load_rnascope_summary_files")
    rscope_dt
}


#' Load cell-level source data files
#'
#' Discovers per-sample cell data CSVs written by
#' [write_all_package_data()] and assembles them into a
#' single data frame. Cohort samples are merged with clinical metadata from
#' [load_meta_data()]; control samples have their identifiers
#' standardized.
#'
#' @return A data frame with all cell source file paths, sample identifiers,
#'   assay grouping, and (for cohort samples) clinical metadata.
#' @examples
#' \dontrun{
#' cell_df <- load_cell_source_files()
#' }
#' @export
load_cell_source_files <- function() {
    pkg_data_dir <- get_wrangled_cell_data_dir()

    all_cell_data_files <- list.files(
        pkg_data_dir,
        pattern = "\\.cell_data\\.csv$",
        recursive = TRUE
    )
    if(length(all_cell_data_files) == 0){
      stop("No cell data files found! Search path:\n", pkg_data_dir)
    }

    cell_df <- data.frame(file = all_cell_data_files, stringsAsFactors = FALSE)
    cell_df <- tidyr::separate(
        cell_df,
        col = "file",
        sep = "/",
        into = c("assay", "image_name"),
        remove = FALSE
    )
    cell_df$image_name <- sub("\\..+", "", cell_df$image_name)
    cell_df$name <- cell_df$image_name

    cell_df <- cell_df |>
        dplyr::mutate(
            name = sub("_ ?[cC]ro.+", "", .data$name),
            name = sub("^[0-9]+_", "", .data$name),
            # name = sub("EBER-LMP1-EBNA1", "PosCTL", .data$name),
            name = gsub("_Rescanned", "", .data$name)
        )  |>
        dplyr::mutate( #Phenocycler specific
            # The Control slide is the negative-control slide (see ?probe_controls).
            name = sub("_Control_", "_NegCTL_", .data$name)
        ) |>
        dplyr::mutate(
            code_type = "cohort",
            code_type = ifelse(grepl("(CTL)|(EBER)|(Test)", .data$name), "control", .data$code_type)
        ) |>
        dplyr::mutate(
            name = gsub("-", "_", .data$name),
            name = sub("^CTEBV", "CTEBV_", .data$name),
            name = sub("_Scan[0-9]", "", .data$name),
            name = sub("CellPellet_", "", .data$name)
        )

    ## `D-EB-12_D-EB-33_Scan5` is one Phenocycler scan whose file name carries two
    ## case IDs. It was dropped for years on the assumption that it holds two
    ## sections that cannot be told apart. It holds only D_EB_33.
    ##
    ## Evidence (P1 `34`/`36`, 2026-09-30): the scan's cells form three large round
    ## tissue pieces, and they match D_EB_33's own RNAscope 4plex and 3plex+IF
    ## sections in shape, size and arrangement at a common micron scale -- serial
    ## sections of one block. D_EB_12's tissue, in BOTH its own Phenocycler scan and
    ## its RNAscope 4plex one, is many small fragments and appears nowhere in it.
    ## D_EB_12 has its own Phenocycler cell table either way, so nothing is pooled.
    ##
    ## `image_name` keeps the original file name, so the provenance stays visible.
    MERGED_SCAN_SAMPLE <- c(D_EB_12_D_EB_33 = "D_EB_33")
    hit <- cell_df$name %in% names(MERGED_SCAN_SAMPLE)
    cell_df$name[hit] <- MERGED_SCAN_SAMPLE[cell_df$name[hit]]

    cell_df$sample_id <- cell_df$name

    cell_df.by_type <- split(cell_df, cell_df$code_type)
    meta_df <- load_meta_data()

    cell_df.by_type$cohort <- merge(cell_df.by_type$cohort, meta_df, all.x = TRUE)

    valid = cell_df.by_type$cohort$sample_id %in% meta_df$sample_id
    # cell_df.by_type$cohort[!valid,]

    stopifnot(all(cell_df.by_type$cohort$sample_id %in% meta_df$sample_id))

    cell_df.by_type$control <- cell_df.by_type$control |>
        dplyr::mutate(sample_id = sub("_2$", "", .data$sample_id)) |>
        # dplyr::mutate(
        #   control_type = ifelse(grepl("PosCTL", .data$sample_id), "PosCTL", "NegCTL")
        # ) |>
        dplyr::mutate(sample_id = sub("CellPelletSlide_", "", .data$sample_id))|>
        dplyr::mutate(sample_id = sub("_Phenocycler", "", .data$sample_id)) %>%
        dplyr::mutate(sample_id = sub("_EBER_LMP1_EBNA1", "", .data$sample_id)) %>%
        dplyr::mutate(sample_id = sub("EBER_LMP1_EBNA1_", "", .data$sample_id)) %>%

        dplyr::mutate(sample_id = sub("Test_", "", .data$sample_id))

    cell_df.by_type$control = cell_df.by_type$control %>%
        mutate(probe_control = "") %>%
        mutate(probe_control = ifelse(grepl("PosCTL", sample_id), "positive_probe", probe_control)) %>%
        mutate(probe_control = ifelse(grepl("NegCTL", sample_id), "negative_probe", probe_control))

    #split(cell_df.by_type$control, cell_df.by_type$control$probe_control)

    cell_df.by_type$control = cell_df.by_type$control %>%
        mutate(sample_id = sub("_?((Neg)|(Pos))CTL_?", "", sample_id))

    setdiff(cell_df.by_type$control$sample_id, meta_df$sample_id)

    cell_df.by_type$control = merge(cell_df.by_type$control, meta_df, all.x = TRUE)
    # cell_df.by_type$control = cell_df.by_type$control |>
    # dplyr::group_by(.data$file) |>
    # dplyr::mutate(
    #   control_group = sub(.data$control_type, "", .data$sample_id),
    #   control_group = sub("^_", "", .data$control_group),
    #   control_group = sub("_$", "", .data$control_group),
    #   sample_id = paste(.data$control_group, .data$control_type, sep = "_")
    # ) |>
    # dplyr::ungroup()

    final_df = dplyr::bind_rows(cell_df.by_type$cohort, cell_df.by_type$control)

    final_df = final_df %>% dplyr::mutate(probe_control = ifelse(is.na(probe_control), "", probe_control))

    final_df$sample_id <- sub("_?NegCTL", "", final_df$sample_id)
    final_df$sample_id <- sub("_?PosCTL", "", final_df$sample_id)
    final_df$sample_id <- sub("^_", "", final_df$sample_id)
    final_df$name = NULL
    final_df$project_name <- assay_to_project_name[final_df$assay]
    final_df = .df_prep(final_df)

    #add cell counts
    count_file = dir(get_wrangled_cell_data_dir(), pattern = "cell_counts.txt", full.names = TRUE)
    if (length(count_file) != 1L) {
        stop(
            "Expected exactly one cell_counts.txt in ", get_wrangled_cell_data_dir(),
            " but found ", length(count_file), ".",
            call. = FALSE
        )
    }
    tmp = utils::read.table(count_file, sep = "\n")
    tmp$V1 = sub(" +", "", tmp$V1)
    tmp$V1 = sub(" ", "\t", tmp$V1)
    cell_counts = tmp %>% tidyr::separate(V1, c("cell_count", "file"), sep = "\t")
    cell_counts$cell_count = as.numeric(cell_counts$cell_count)
    # cell_counts.txt is a `wc -l`-style listing whose last line is the grand
    # total; it is not a sample and must not become a data row.
    cell_counts = cell_counts[cell_counts$file != "total", , drop = FALSE]
    final_df = merge(final_df, cell_counts, all.x = TRUE)

    .warn_probe_controls(final_df, "load_cell_source_files")
    final_df
}
