# Same recipe as the README, in base R, then a cell-by-cell comparison with the
# transcription PMC9526749-source-data-images.csv. Run: Rscript replay.R
ctrl <- function(n, sd) { x <- abs(rnorm(n, 1, sd)); x / mean(x) }
ev <- function(n) ctrl(n, 0.5 + abs(rnorm(1, 0, 0.1)))
oe <- function(n, f) abs(rnorm(n, rnorm(1, f, f / 4), f / 2 + abs(rnorm(1, 0, f / 4))))
fig3 <- function(n, f) {
  out <- c()
  for (k in 1:4) out <- c(out, ev(n[2 * k - 1]), oe(n[2 * k], f))
  out
}
gen <- list()
set.seed(1234)
gen[["Fig.3|O"]] <- fig3(c(85, 73, 78, 76, 82, 81, 76, 83), 0.45)
gen[["Fig.3|S"]] <- fig3(c(89, 78, 79, 83, 81, 90, 77, 81), 0.4)
set.seed(1111)
gen[["Fig.3|W"]] <- fig3(c(88, 87, 81, 82, 85, 90, 79, 91), 2.2)
set.seed(111)
gen[["Fig.3|AA"]] <- fig3(c(76, 80, 77, 79, 72, 75, 73, 71), 2)
S1 <- "Supplementary Figure 1f,g, l"
set.seed(1234)
hipk3_wt <- ctrl(69, 0.31);  hipk3_si <- abs(rnorm(67, 0.325, 0.234))
specc1_wt <- ctrl(64, 0.27); specc1_si <- abs(rnorm(70, 0.3055, 0.2587))
adarb1_wt <- ctrl(62, 0.29); adarb1_si <- abs(rnorm(68, 0.273, 0.195))
gen[[paste0(S1, "|C")]] <- c(hipk3_wt, specc1_wt, adarb1_wt, hipk3_si, specc1_si, adarb1_si)
set.seed(1234)
hipk3_wt <- ctrl(65, 0.26);  hipk3_si <- abs(rnorm(65, 0.2, 0.21))
specc1_wt <- ctrl(63, 0.34); specc1_si <- abs(rnorm(66, 0.23, 0.2))
adarb1_wt <- ctrl(67, 0.21); adarb1_si <- abs(rnorm(68, 0.25, 0.18))
gen[[paste0(S1, "|G")]] <- c(hipk3_wt, specc1_wt, adarb1_wt, hipk3_si, specc1_si, adarb1_si)
S3 <- "Supplementary Figure 3a-f"
set.seed(1561); ev_r <- abs(rnorm(65, 1, 0.3));  kd_r <- abs(rnorm(65, 1.05, 0.4))
set.seed(1502); ev_d <- abs(rnorm(67, 1, 0.3));  kd_d <- abs(rnorm(67, 0.95, 0.3))
gen[[paste0(S3, "|B")]] <- c(ev_r, ev_d, kd_r, kd_d)
set.seed(1578); ev_r <- abs(rnorm(63, 1, 0.3));  kd_r <- abs(rnorm(63, 1.1, 0.4))
set.seed(1664); ev_d <- abs(rnorm(68, 1, 0.34)); kd_d <- abs(rnorm(68, 0.9, 0.42))
gen[[paste0(S3, "|E")]] <- c(ev_r, ev_d, kd_r, kd_d)
set.seed(1234)
gen[[paste0(S3, "|H")]] <- c(ctrl(65, 0.3), ctrl(65, 0.28), abs(rnorm(65, 1, 0.32)), abs(rnorm(65, 1, 0.35)))
set.seed(1243)
gen[[paste0(S3, "|K")]] <- c(ctrl(68, 0.35), ctrl(68, 0.34), abs(rnorm(68, 1, 0.33)), abs(rnorm(68, 1, 0.31)))
set.seed(123)
gen[[paste0(S3, "|N")]] <- c(ctrl(65, 0.3), ctrl(65, 0.33), abs(rnorm(65, 1, 0.32)), abs(rnorm(65, 1, 0.35)))
set.seed(123)
gen[[paste0(S3, "|Q")]] <- c(ctrl(67, 0.36), ctrl(67, 0.39), abs(rnorm(67, 1, 0.31)), abs(rnorm(67, 1, 0.29)))

# The 18 cells that differ in the last bits only (see README, "Not explained").
last_bit <- c(paste0("Fig.3|", c("W102", "W112", "W155", "W171", "W174")),
              paste0(S1, "|", c("C205", "C211", "C221", "C233", "C261", "C274",
                                "C319", "C332", "C364", "C391", "C398")),
              paste0(S3, "|", c("H212", "H230")))

# The workbook stores 15 significant digits, rounded half up from the shortest decimal
# form of the double (0.4299104611211585 -> 0.429910461121159).
stored15 <- function(x) sapply(x, function(v) {
  for (nd in 15:17) { s <- sprintf("%.*e", nd - 1, v); if (as.numeric(s) == v) break }
  if (nd == 15) return(v)
  m <- sub("e.*", "", s); e <- sub(".*e", "e", s)
  neg <- startsWith(m, "-"); digits <- gsub("[^0-9]", "", m)
  keep <- as.numeric(substr(digits, 1, 15)) + (as.integer(substr(digits, 16, 16)) >= 5)
  ks <- formatC(keep, format = "f", digits = 0)
  shift <- nchar(ks) - 15                                 # 999.. rounded up to 1000..
  out <- as.numeric(paste0(substr(ks, 1, 1), ".", substr(ks, 2, nchar(ks)), "e",
                           as.integer(sub("e", "", e)) + shift))
  if (neg) -out else out
})

d <- read.csv("PMC9526749-source-data-images.csv", stringsAsFactors = FALSE, check.names = FALSE)
d$key <- paste0(d$sheet, "|", sub("[0-9]+$", "", d$cell))
n_ok <- 0; n_claimed <- 0; n_last <- 0; bad <- 0
for (k in names(gen)) {
  rows <- d[d$key == k, ]
  g <- gen[[k]]
  stopifnot(nrow(rows) == length(g))
  p <- as.numeric(rows$value)
  ok <- p == stored15(g)
  listed <- paste0(rows$sheet, "|", rows$cell) %in% last_bit
  n_last <- n_last + sum(listed)
  bad <- bad + sum(listed & (ok | abs(p - g) > 1e-14))
  n_claimed <- n_claimed + sum(!listed); n_ok <- n_ok + sum(ok & !listed)
  cat(sprintf("%-30s column %-2s: %d of %d cells reproduced\n", rows$sheet[1], sub(".*\\|", "", k), sum(ok), length(g)))
}
cat(n_last, "further cells differ from the generated value by at most 1e-14 (not claimed).\n")
cat(n_ok, "of", n_claimed, "claimed cells reproduced in R at the stored precision (15 significant digits).\n")
if (n_ok != n_claimed || bad > 0) quit(status = 1)
