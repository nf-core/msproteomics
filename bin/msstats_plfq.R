#!/usr/bin/env Rscript

# R script to run MSstats for LFQ data.
# License: Apache 2.0
# Author: Dai Chengxin, Julianus Pfeuffer, Yasset Perez-Riverol

# load the MSstats library
require(MSstats)
require(tibble)
require(data.table)

### Begining Functions section

#' Inizialize the TMT and LFQ parameters
#'
#' @param usage message to exit the script analysis
#'
#' @return
initialize_msstats <- function(usage) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) < 1) {
        print(usage)
        stop("At least the first argument must be supplied (input csv).", call. = FALSE)
    }
    if (length(args) < 2) {
        args[2] <- "pairwise"
    }

    if (length(args) < 3) {
        # default control condition
        args[3] <- ""
    }

    if (length(args) < 4) {
        # removeOneFeatProts
        args[4] <- FALSE
    }
    # The first nine positions are the original CLI. Strip this named option
    # before interpreting additional positional arguments.
    input_format <- "openms"
    option <- which(seq_along(args) > 9L & startsWith(args, "--input-format="))
    if (length(option)) {
        if (length(option) > 1L) stop("Specify --input-format only once", call. = FALSE)
        input_format <- sub("^--input-format=", "", args[option])
        if (!input_format %in% c("openms", "fragpipe", "diann")) {
            stop("--input-format must be diann, openms or fragpipe", call. = FALSE)
        }
        args <- args[-option]
    }
    mbr <- TRUE
    option <- which(seq_along(args) > 9L & startsWith(args, "--diann-mbr="))
    if (length(option)) {
        if (length(option) != 1L || input_format != "diann" ||
            !args[option] %in% c("--diann-mbr=true", "--diann-mbr=false")) {
            stop("Specify --diann-mbr=true or --diann-mbr=false once for DIA-NN input only.", call. = FALSE)
        }
        mbr <- args[option] == "--diann-mbr=true"
        args <- args[-option]
    }
    return(list(args = args, input_format = input_format, mbr = mbr))
}

#' Handle the number of contrasts in the differential expression analysis.
#' It returns a matrix of the contrasts to be analyzed.
#'
#' @param l
#' @param contrast_str
#' @param lvls number of doncitions
#'
#' @return
#'
parse_contrasts <- function(l, contrast_str, lvls) {
    if (contrast_str == "pairwise") {
        if (control_str == "") {
            contrast_mat <- matrix(nrow = l * (l - 1) / 2, ncol = l, dimnames = list(Contrasts = rep(NA, l * (l - 1) / 2), Levels = lvls))
            c <- 1
            for (i in 1:(l - 1)) {
                for (j in (i + 1):l) {
                    comparison <- rep(0, l)
                    comparison[i] <- 1
                    comparison[j] <- -1
                    contrast_mat[c,] <- comparison
                    rownames(contrast_mat)[c] <- paste0(lvls[i], "-", lvls[j])
                    c <- c + 1
                }
            }
        } else {
            control <- which(as.character(lvls) == control_str)
            if (length(control) == 0) {
                stop("Control condition not part of found levels.", call. = FALSE)
            }
            contrast_mat <- matrix(nrow = l - 1, ncol = l, dimnames = list(Contrasts = rep(NA, l - 1), Levels = lvls))
            c <- 1
            for (j in setdiff(1:l, control)) {
                comparison <- rep(0, l)
                comparison[control] <- -1
                comparison[j] <- 1
                contrast_mat[c,] <- comparison
                rownames(contrast_mat)[c] <- paste0(lvls[j], "-", lvls[control])
                c <- c + 1
            }
        }
    } else {
        if (grepl("(^|;)[[:space:]]*(;|$)", contrast_str)) {
            stop("Empty contrast in --contrasts", call. = FALSE)
        }
        contrast_lst <- strsplit(contrast_str, ";", fixed = TRUE)[[1]]
        contrast_mat <- make_contrasts(contrast_lst, lvls)
    }
    print("Contrasts to be tested:")
    print(contrast_mat)
    return(contrast_mat)
}

#' Build one row of coefficients per explicit contrast, one column per condition.
make_contrasts <- function(contrasts, levels) {
    if (is.factor(levels)) levels <- levels(levels)
    if (!is.character(levels)) levels <- colnames(levels)

    l <- length(levels)
    if (l < 1){
        stop("No levels given")
    }

    ncontr <- length(contrasts)
    if (ncontr < 1){
        stop("No contrasts given")
    }

    if (anyNA(levels) || any(!nzchar(trimws(levels)))) {
        stop("Condition names must be nonempty", call. = FALSE)
    }

    contrastmat <- matrix(0, ncontr, l, dimnames = list(Contrasts = contrasts, Levels = levels))
    for (j in seq_along(contrasts)) {
        fail <- function(reason) {
            stop(paste0("Contrast '", contrasts[j], "' ", reason, " (conditions: ",
                        paste(levels, collapse = ", "), ")"), call. = FALSE)
        }
        parsed <- tryCatch(parse(text = quote_levels(contrasts[j], levels), keep.source = TRUE),
                           error = function(e) fail("is malformed"))
        if (length(parsed) != 1L || any(getParseData(parsed)$token == "COMMENT")) {
            fail("must contain one expression")
        }
        names_used <- all.vars(parsed)
        if (!length(names_used)) fail("names no condition of the input")
        unknown <- setdiff(names_used, levels)
        if (length(unknown)) fail(paste0("names '", unknown[1], "', not a condition of the input"))

        contrastmat[j, ] <- contrast_value(parsed[[1]], levels, fail)
    }
    return(contrastmat)
}

# Read only linear combinations of condition indicators. Numeric labels are
# conditions in sums and differences, but a divisor is always a scalar.
contrast_value <- function(x, levels, fail, weight = FALSE) {
    if (is.name(x)) {
        if (!weight) return(as.numeric(levels == as.character(x)))
        x <- suppressWarnings(as.numeric(as.character(x)))
    }
    if (weight && is.numeric(x) && is.finite(x)) return(x)
    if (!is.call(x) || !is.name(x[[1]])) fail("expected a condition or a numeric weight")

    op <- as.character(x[[1]])
    if (length(x) == 2L && op %in% c("+", "-", "(")) {
        value <- contrast_value(x[[2]], levels, fail, weight)
        return(if (op == "-") -value else value)
    }
    if (length(x) != 3L || !op %in% c("+", "-", "*", "/")) fail("uses unsupported syntax")

    left <- x[[2]]
    right <- x[[3]]
    if (op == "*" && !weight) {
        # Prefer a literal as the coefficient. If both sides name conditions,
        # a leading number wins: 2*3 is twice group 3, even with a group 2.
        first <- left
        while (is.call(first) && length(first) == 2L) first <- first[[2]]
        numeric_label <- is.name(first) && is.finite(suppressWarnings(as.numeric(as.character(first))))
        if (!length(all.vars(left)) || (numeric_label && length(all.vars(right)))) {
            left <- x[[3]]
            right <- x[[2]]
        }
    }
    a <- contrast_value(left, levels, fail, weight)
    b <- contrast_value(right, levels, fail, weight || op %in% c("*", "/"))
    value <- switch(op, "+" = a + b, "-" = a - b, "*" = a * b, "/" = a / b)
    if (!all(is.finite(value))) fail("has non-finite coefficients")
    value
}

#' Quote the condition names in one contrast so R reads each as a name
#'
#' Conditions are the samplesheet's text: 1, 2, TRUE, 10uM or WT-1 are not R names, and
#' parse() would read "2-1" as the number 1 and "TRUE-FALSE" as 1, a row that compares nothing.
#' A condition is matched, longest name first, where it starts and ends at the contrast's start or
#' end, a space or one of + - * / ( ).
#'
#' @param contrast one contrast, e.g. "2-1" or "WT-1 - KO-1"
#' @param levels the input's conditions
#'
#' @return the contrast with each condition backquoted, e.g. "`2`-`1`"
quote_levels <- function(contrast, levels) {
    boundary <- c("", " ", "\t", "+", "-", "*", "/", "(", ")")
    ordered <- levels[order(nchar(levels), decreasing = TRUE)]
    out <- character(0)
    i <- 1
    n <- nchar(contrast)
    while (i <= n) {
        matched <- NA_character_
        # In a weight such as 1e-2, the exponent is part of the number even if a group is named 2.
        prev <- substr(contrast, i - 1, i - 1)
        exponent <- prev %in% c("+", "-") &&
            grepl("(^|[[:blank:]+*/()-])([0-9]+[.]?[0-9]*|[.][0-9]+)[eE]$", substr(contrast, 1, i - 2))
        if (prev %in% boundary && !exponent) {
            for (lvl in ordered) {
                end <- i + nchar(lvl) - 1
                if (substr(contrast, i, end) == lvl && substr(contrast, end + 1, end + 1) %in% boundary) {
                    matched <- lvl
                    break
                }
            }
        }
        if (is.na(matched)) {
            out <- c(out, substr(contrast, i, i))
            i <- i + 1
        } else {
            out <- c(out, paste0("`", gsub("([`\\\\])", "\\\\\\1", matched), "`"))
            i <- i + nchar(matched)
        }
    }
    return(paste(out, collapse = ""))
}

#' Get missing samples by condition
#'
#' @param processedData
#'
#' @return
get_missing_in_condition <- function(processedData) {
        p <- processedData
        n_samples <- aggregate(p$SUBJECT, by = list(p$GROUP), FUN = function(x) {return(length(unique(as.numeric(x))))})
        colnames(n_samples) <- c("GROUP", "n_samples")
        p <- p[complete.cases(p["LogIntensities"]),][,c("Protein", "GROUP", "SUBJECT")]
        p_dup <- p[!duplicated(p),]
        p_dup_agg <- aggregate(p_dup$SUBJECT, by = list(p_dup$Protein, p_dup$GROUP), length)
        colnames(p_dup_agg) <- c("Protein", "GROUP", "non_na")
        agg_join <- merge(p_dup_agg, n_samples, by = "GROUP")
        agg_join$missingInCondition <- 1 - agg_join$non_na / agg_join$n_samples

        p <- dcast(setDT(agg_join), Protein~GROUP, value.var = "missingInCondition")
        return(p)
    }

#' Read the dataProcess options from the script's arguments 10 to 12
#'
#' MSstats dataProcess normalizes, imputes and selects features per protein before it summarizes runs.
#' The defaults are MSstats' own (equalizeMedians, MBimpute = TRUE, n_top_feature = 3), so a run that
#' gives none of these arguments summarizes as before.
#'
#' @param args the script's arguments: 10 normalization (equalizeMedians or none), 11 MBimpute
#'   (true or false), 12 n_top_feature (a positive integer, used with featureSubset = "topN")
#'
#' @return list of normalization, MBimpute and n_top_feature for dataProcess
dataprocess_options <- function(args) {
    value <- function(i, default) {
        if (length(args) >= i && !is.na(args[i]) && nzchar(args[i])) args[i] else default
    }
    # quantile is left out: preprocessCore's threaded normalize.quantiles in the bioconda build stops with
    # "return code from pthread_create() is 22". globalStandards needs nameStandards, which is not passed.
    normalizations <- list(equalizeMedians = "equalizeMedians", none = FALSE)
    normalization <- value(10, "equalizeMedians")
    if (!normalization %in% names(normalizations)) {
        stop(paste0("MSstats normalization '", normalization, "' is not one of ",
                    paste(names(normalizations), collapse = ", ")), call. = FALSE)
    }
    mbimpute <- tolower(value(11, "true"))
    if (!mbimpute %in% c("true", "false")) {
        stop(paste0("MSstats MBimpute '", mbimpute, "' is not true or false"), call. = FALSE)
    }
    n_top <- value(12, "3")
    if (!grepl("^[1-9][0-9]*$", n_top)) {
        stop(paste0("MSstats n_top_feature '", n_top, "' is not a positive integer"), call. = FALSE)
    }
    return(list(normalization = normalizations[[normalization]], MBimpute = mbimpute == "true",
                n_top_feature = as.integer(n_top)))
}

#' Write MSstats' run-level protein summaries
#'
#' One row per protein and run: the log2 abundance (LogIntensities) that groupComparison tests, with the
#' run's GROUP (condition) and SUBJECT (BioReplicate) and MSstats' per-run counts of measured, missing and
#' imputed features. Tab-separated, as the comparisons table.
#'
#' @param protein_level ProteinLevelData of dataProcess
#' @param prefix output prefix
#'
#' @return the file name written
write_protein_level <- function(protein_level, prefix) {
    file <- paste0(prefix, "_protein_level.csv")
    write.table(protein_level, file = file, quote = FALSE, sep = "\t", row.names = FALSE)
    return(file)
}

#' Read the MSstats input table, with the Condition column as text
#'
#' @param csv_input path of the MSstats input CSV
#' @param input_format "openms" for DIA-NN or "fragpipe" for IonQuant
#'
#' @return data.frame of the input; Condition keeps names such as T, F or 01 as written
read_msstats_input <- function(csv_input, input_format = "openms") {
    classes <- c(Condition = "character", Run = "character")
    # IonQuant supplies subject identifiers. Keep labels such as 01 distinct from 1.
    if (input_format == "fragpipe") classes["BioReplicate"] <- "character"
    data <- read.csv(csv_input, colClasses = classes)
    if (input_format == "fragpipe") {
        for (field in c("Condition", "BioReplicate", "Run")) {
            if (!field %in% names(data) || anyNA(data[[field]]) || any(!nzchar(trimws(data[[field]])))) {
                stop("IonQuant's MSstats table requires a nonempty ", field, " on every row.", call. = FALSE)
            }
        }
        # A subject may occur in several conditions, but each run has one assignment.
        design <- unique(data[c("Run", "Condition", "BioReplicate")])
        if (anyDuplicated(design$Run)) {
            stop("IonQuant assigned conflicting Condition or BioReplicate values to the same Run.", call. = FALSE)
        }
    }
    return(data)
}

# MSstatsConvert 1.16.0 removes punctuation from Run before joining the
# annotation (R/utils_dt_operations.R, .standardizeColnames). Check the
# original names before that join. Do not renumber runs or alter the inputs.
original_run_names <- function(runs) {
    original <- unique(as.character(runs))
    if (!length(original) || anyNA(original) || any(!nzchar(trimws(original)))) {
        stop("MSstats requires a nonempty Run for every file.", call. = FALSE)
    }
    converted <- gsub("[][ .%/+]", "", gsub("#", "X", original, fixed = TRUE))
    if (any(!nzchar(converted))) {
        stop("MSstatsConvert would erase the run name: ", original[which(!nzchar(converted))[1L]], call. = FALSE)
    }
    duplicate <- anyDuplicated(converted)
    if (duplicate) {
        conflict <- original[converted == converted[duplicate]]
        stop("MSstatsConvert would merge distinct runs: ", paste(conflict, collapse = ", "),
             ". Use distinct spectra filenames after punctuation removal.", call. = FALSE)
    }
    setNames(original, converted)
}

restore_run_names <- function(runs, originals) {
    restored <- unname(originals[as.character(runs)])
    if (anyNA(restored)) {
        stop("MSstatsConvert returned an unknown Run: ", runs[which(is.na(restored))[1L]], call. = FALSE)
    }
    restored
}

### End Function Sections

char_to_boolean <- c("true"=TRUE, "false"=FALSE)
usage <- "Rscript msstats_plfq.R input.csv [list of contrasts or 'pairwise'] [default control condition or ''] ... [--input-format=openms|fragpipe|diann] [--diann-mbr=true|false]"

cli <- initialize_msstats(usage = usage)
args <- cli$args

removeOneFeatProts <- args[4]
if(typeof(removeOneFeatProts) == 'character'){
    removeOneFeatProts <- char_to_boolean[removeOneFeatProts]
}

if (length(args)<5) {
    # keeps features with only one or two measurements across runs
    args[5] <- TRUE
}
removeFewMeasurements <- args[5]

if(typeof(removeFewMeasurements) == 'character'){
    removeFewMeasurements <- char_to_boolean[removeFewMeasurements]
}

if (length(args)<6) {
    # which features to use for quantification per protein: 'top3' or 'highQuality' which removes outliers only"
    args[6] <- 'top3'
}
if (length(args)<7) {
    # which summary method to use: 'TMP' (Tukey's median polish) or 'linear' (linear mixed model)
    args[7] <- 'TMP'
}
if (length(args)<8) {
    # outputPrefix
    args[8] <- './msstats'
}
if (length(args)<9) {
    # adjusted p-value threshold
    args[9] <- 0.05
}

csv_input <- args[1]
contrast_str <- args[2]
control_str <- args[3]
# checked before the input is read, so a wrong value stops the task at once
dataprocess_opts <- dataprocess_options(args)

# A native DIA-NN report has no design columns. Check the annotation first
# so studies with a single run can skip fitting before expanding fragments.
if (cli$input_format == "diann") {
    source("msstats_diann.R")
    data <- read_diann_design("experimental_design.tsv")
} else {
    data <- read_msstats_input(csv_input, cli$input_format)
}

# Check for sufficient data before processing
originals <- original_run_names(data$Run)
n_runs <- length(originals)
lvls <- levels(as.factor(data$Condition))
l <- length(lvls)

if (n_runs < 2) {
    print(paste0("Insufficient data for statistical analysis: ", n_runs, " run(s). ",
                 "MSstats requires at least 2 runs. Skipping."))
    # Write empty results so downstream processes have expected outputs
    write.csv(data.frame(), file=paste0(args[8], "_comparisons.csv"), row.names=FALSE)
} else {

if (cli$input_format == "diann") {
    quant <- convert_diann(csv_input, "experimental_design.tsv", removeOneFeatProts,
                           removeFewMeasurements, mbr = cli$mbr)
} else {
    converter <- switch(cli$input_format,
                        openms = OpenMStoMSstatsFormat,
                        fragpipe = MSstatsConvert::FragPipetoMSstatsFormat)
    quant <- converter(data, removeProtein_with1Feature = removeOneFeatProts,
                       removeFewMeasurements = removeFewMeasurements)
}

# Restore the source label before MSstats captures originalRUN, even when
# features have been filtered out or reordered.
quant$Run <- restore_run_names(quant$Run, originals)

# process data
processed.quant <- dataProcess(quant, censoredInt = 'NA', featureSubset = args[6], summaryMethod = args[7],
                               normalization = dataprocess_opts$normalization,
                               MBimpute = dataprocess_opts$MBimpute,
                               n_top_feature = dataprocess_opts$n_top_feature)
write_protein_level(processed.quant$ProteinLevelData, args[8])

if (l < 2) {
    print(paste0("Only ", l, " condition found: protein-level summaries written, no contrasts to test. ",
                 "If this is not the case, please check your experimental design."))
    write.csv(data.frame(), file=paste0(args[8], "_comparisons.csv"), row.names=FALSE)
} else {
    contrast_mat <- parse_contrasts(l = l, contrast_str = contrast_str, lvls = lvls)
    print ("Contrasts to be tested:")
    print (contrast_mat)
    test.MSstats <- groupComparison(contrast.matrix=contrast_mat, data=processed.quant)

    mic <- get_missing_in_condition(processed.quant$ProteinLevelData)
    test.MSstats$ComparisonResult <- merge(x=test.MSstats$ComparisonResult, y=mic, by="Protein")
    commoncols <- intersect(colnames(mic), colnames(test.MSstats$ComparisonResult))
    test.MSstats$ComparisonResult[, commoncols] <- apply(test.MSstats$Comparison[, commoncols], 2, function(x) {x[is.na(x)] <- 1; return(x)})

    #write all comparisons into one CSV file
    write.table(test.MSstats$ComparisonResult, file=paste0(args[8],"_comparisons.csv"), quote=FALSE, sep='\t', row.names = FALSE)

    valid_comp_data <- test.MSstats$ComparisonResult[!is.na(test.MSstats$ComparisonResult$pvalue), ]
    if (nrow(valid_comp_data[!duplicated(valid_comp_data$Protein),]) < 2) {
        warning("Warning: Not enough proteins with valid p-values for comparison. Skipping groupComparisonPlots step!")
    } else {
        groupComparisonPlots(data=test.MSstats$ComparisonResult, type="ComparisonPlot", sig=as.numeric(args[9]),
                        width=12, height=12,dot.size = 2)

        groupComparisonPlots(data=valid_comp_data, type="VolcanoPlot", sig=as.numeric(args[9]),
                            width=12, height=12,dot.size = 2)

        # Otherwise it fails since the behaviour is undefined
        if (nrow(contrast_mat) > 1) {
            groupComparisonPlots(data=test.MSstats$ComparisonResult, type="Heatmap", sig=as.numeric(args[9]),
                                width=12, height=12,dot.size = 2)
        }
    }

}
} # end sufficient data check
