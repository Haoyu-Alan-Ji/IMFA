# Run: Rscript report_phase1.R --method=A --p=20 --data-seed=200
file_arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)
if (!length(file_arg)) stop('Run with Rscript report_phase1.R')
root <- dirname(normalizePath(sub('^--file=', '', file_arg[1])))
source(file.path(root, 'R', 'phase1_bridge.R'))
source(file.path(root, 'R', 'phase1_diagnostics.R'))
fields <- strsplit(sub('^--', '', commandArgs(TRUE)), '=', fixed = TRUE)
args <- list()
for (x in fields) {
  if (length(x) != 2L) stop('Use --key=value')
  args[[x[1L]]] <- x[2L]
}
opt <- function(key, default) if (is.null(args[[key]])) default else args[[key]]
method <- opt('method', 'A')
config <- opt('config', 'pilot')
if (!grepl('^[A-Za-z0-9_-]+$', config)) stop('Invalid --config')
p <- as.integer(opt('p', '20'))
data_seed <- as.integer(opt('data-seed', '200'))
max_pairs <- as.integer(opt('max-pairs', '256'))
pattern <- sprintf('^%s_p%d_d%d_%s_s[0-9]+\\.rds$', method, p, data_seed, config)
paths <- list.files(file.path(root, 'results'), pattern = pattern, full.names = TRUE)
if (length(paths) < 2L) stop('At least two independent chain files are required; found ', length(paths))
summary <- do.call(rbind, lapply(paths, phase1_summary_run))
comp <- phase1_compare_chains(paths, max_pairs = max_pairs)
for (nm in names(comp)) summary[[nm]] <- comp[[nm]]
summary_file <- file.path(root, 'results', sprintf('%s_p%d_d%d_%s_summary.csv', method, p, data_seed, config))
fig_file <- file.path(root, 'results', sprintf('%s_p%d_d%d_%s_diagnostic.png', method, p, data_seed, config))
write.csv(summary, summary_file, row.names = FALSE)
phase1_diagnostic_figure(paths, fig_file)
print(summary, row.names = FALSE)
cat('Saved:', summary_file, 'and', fig_file, '\n')
