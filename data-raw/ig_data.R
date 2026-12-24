# Generates data/ig_data.rda (1000 subjects) and data/ig_data_sample.rda (300 subjects)
set.seed(20260401)

rinvgauss_msh <- function(n, mean, shape) {
  v <- rnorm(n); y <- v * v; mu2 <- mean * mean
  x <- mean + (mu2 * y) / (2 * shape) -
    (mean / (2 * shape)) * sqrt(4 * mean * shape * y + mu2 * y * y)
  ifelse(runif(n) <= mean / (mean + x), x, mu2 / x)
}

n_subjects <- 1000L
lam_true   <- 80
q_true     <- 5
gam_true   <- 160
beta_true  <- c(x_tvc = -0.8, groupB = -0.3, segmentII = 0.3, segmentIII = -0.4)

psi  <- rgamma(n_subjects, shape = q_true, rate = gam_true)
n_tx <- 1L + rpois(n_subjects, 2.2)
ids  <- rep(seq_len(n_subjects), times = n_tx)

group_s   <- factor(sample(c("A", "B"), n_subjects, replace = TRUE), levels = c("A", "B"))
segment_s <- factor(sample(c("I", "II", "III"), n_subjects, replace = TRUE,
                           prob = c(0.55, 0.25, 0.20)), levels = c("I", "II", "III"))

df <- data.frame(
  Id      = ids,
  x_tvc   = round(rbeta(length(ids), 2, 6), 2),
  group   = rep(group_s, times = n_tx),
  segment = rep(segment_s, times = n_tx)
)

X   <- model.matrix(~ x_tvc + group + segment, data = df)[, -1, drop = FALSE]
eta <- c(X %*% beta_true[colnames(X)])
y   <- rinvgauss_msh(length(ids), mean = 1 / rep(psi, times = n_tx), shape = lam_true)

ig_data <- data.frame(
  Id      = df$Id,
  Value   = round(y * exp(eta), 2),
  x_tvc   = df$x_tvc,
  group   = df$group,
  segment = df$segment
)
ig_data$Value <- pmax(ig_data$Value, 0.01)

set.seed(20260402)
keep_ids <- sort(sample(seq_len(n_subjects), 300L))
ig_data_sample <- ig_data[ig_data$Id %in% keep_ids, , drop = FALSE]
rownames(ig_data_sample) <- NULL

dir.create("/home/kartmanlmde/.gemini/antigravity/scratch/InvGaussCov/data",
           showWarnings = FALSE, recursive = TRUE)
save(ig_data,        file = "/home/kartmanlmde/.gemini/antigravity/scratch/InvGaussCov/data/ig_data.rda",        compress = "xz")
save(ig_data_sample, file = "/home/kartmanlmde/.gemini/antigravity/scratch/InvGaussCov/data/ig_data_sample.rda", compress = "xz")
cat(sprintf("Saved ig_data (%d rows, %d subjects) and ig_data_sample (%d rows, %d subjects)\n",
            nrow(ig_data), length(unique(ig_data$Id)),
            nrow(ig_data_sample), length(unique(ig_data_sample$Id))))
