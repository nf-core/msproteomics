# Read the two tables written by diannExperimentalDesign. Sample links the file
# and sample rows. Only the supplied BioReplicate identifies a subject.
read_diann_design <- function(design_path) {
    lines <- readLines(design_path, warn = FALSE)
    split_at <- which(!nzchar(trimws(lines)))
    if (length(split_at) != 1L || split_at < 3L || split_at > length(lines) - 2L) {
        stop("Expected a DIA-NN experimental design with file and sample tables separated by a blank line.")
    }
    read_section <- function(rows, required) {
        x <- read.delim(text = lines[rows], colClasses = "character", na.strings = NULL,
                        quote = "", check.names = FALSE, fill = FALSE)
        for (field in required) {
            if (!field %in% names(x) || any(!nzchar(trimws(x[[field]])))) {
                stop("Missing or empty ", field, " in the DIA-NN experimental design.")
            }
        }
        x
    }
    files <- read_section(seq_len(split_at - 1L), c("Spectra_Filepath", "Fraction", "Sample"))
    samples <- read_section((split_at + 1L):length(lines), c("Sample", "MSstats_Condition", "MSstats_BioReplicate"))
    if (length(unique(files$Fraction)) > 1L) {
        stop("MSstatsConvert's DIA-NN converter does not handle multiple fractions. ",
             "Use --diann_msstats_input quantms for fractionated designs.")
    }
    if (anyDuplicated(samples$Sample)) stop("Duplicate Sample in the DIA-NN sample table.")
    sample_row <- match(files$Sample, samples$Sample)
    if (anyNA(sample_row)) stop("A DIA-NN file references a Sample absent from the sample table.")
    run <- tools::file_path_sans_ext(basename(files$Spectra_Filepath))
    if (anyDuplicated(run)) stop("Duplicate DIA-NN Run in the experimental design. Check the spectra file stems.")
    data.frame(Run = run, Condition = samples$MSstats_Condition[sample_row],
               BioReplicate = samples$MSstats_BioReplicate[sample_row], Fraction = files$Fraction)
}

# Read only the fields used by MSstatsConvert 1.16 for corrected fragment
# intensities. The two-pass DIA-NN report can contain BOTH sets of q-values.
read_diann_report <- function(report_path, mbr) {
    line <- readLines(report_path, n = 1L, warn = FALSE)
    if (!length(line)) stop("Empty DIA-NN report.")
    header <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    required <- c("Run", "Protein.Names", "Modified.Sequence", "Stripped.Sequence",
                  "Precursor.Charge", "Fragment.Quant.Corrected", "Q.Value",
                  if (mbr) c("Lib.Q.Value", "Lib.PG.Q.Value") else c("Global.Q.Value", "Global.PG.Q.Value"))
    missing <- setdiff(required, header)
    if (length(missing)) {
        stop("DIA-NN report is missing required columns: ", paste(missing, collapse = ", "))
    }
    optional <- intersect(c("Precursor.Mz", "Fragment.Info", "Decoy"), header)
    fields <- c(required, optional)
    strings <- intersect(fields, c("Run", "Protein.Names", "Modified.Sequence", "Stripped.Sequence",
                                   "Fragment.Quant.Corrected", "Fragment.Info"))
    report <- data.table::fread(file = report_path, sep = "\t", quote = "", select = fields,
                                colClasses = list(character = strings), data.table = FALSE, showProgress = FALSE)
    if ("Decoy" %in% fields) {
        decoy <- tolower(as.character(report$Decoy))
        if (any(!decoy %in% c("0", "1", "false", "true"))) stop("Invalid Decoy flag in DIA-NN report.")
        report <- report[decoy %in% c("0", "false"), ]
        report$Decoy <- NULL
    }
    if (!nrow(report)) stop("DIA-NN report has no target rows for MSstats.")
    report
}

convert_diann <- function(report_path, design_path, remove_one, remove_few, mbr = TRUE) {
    design <- read_diann_design(design_path)
    report <- read_diann_report(report_path, mbr)
    run_row <- match(report$Run, design$Run)
    if (anyNA(run_row)) {
        stop("DIA-NN Run absent from the experimental design: ", report$Run[which(is.na(run_row))[1L]])
    }
    missing <- setdiff(design$Run, report$Run)
    if (length(missing)) stop("Design Run absent from the DIA-NN report: ", paste(missing, collapse = ", "))

    # MSstatsConvert standardizes punctuation in Run. Use distinct temporary
    # identifiers so that e.g. 'a.1' and 'a1' cannot merge in the annotation.
    annotation <- design[c("Run", "Condition", "BioReplicate")]
    annotation$Run <- paste0("Run", seq_len(nrow(design)))
    report$Run <- annotation$Run[run_row]
    quant <- MSstatsConvert::DIANNtoMSstatsFormat(
        input = report, annotation = annotation, MBR = mbr,
        quantificationColumn = "FragmentQuantCorrected",
        removeProtein_with1Feature = remove_one, removeFewMeasurements = remove_few
    )
    run_row <- match(quant$Run, annotation$Run)
    if (anyNA(run_row)) stop("MSstatsConvert returned a Run absent from the DIA-NN annotation.")
    quant$Run <- design$Run[run_row]
    quant
}
