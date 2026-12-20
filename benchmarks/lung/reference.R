# Independent of the Python export, recodes, estimates and protocol parser.
# Usage: Rscript --vanilla reference.R reference.csv
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
library(survival)
stopifnot(packageDescription("survival")$Version == "3.8-6")
raw <- if (length(args) == 1L) survival::lung else read.csv(args[2])
raw <- raw[c("time", "status", "sex")]
stopifnot(all(na.omit(raw$status) %in% 1:2), all(na.omit(raw$sex) %in% 1:2))
d <- raw[complete.cases(raw), ]
d$event <- d$status == 2
d$female <- as.integer(d$sex == 2)

fit <- coxph(Surv(time, event) ~ female, data = d, ties = "breslow",
             na.action = na.fail, x = TRUE)
beta <- unname(coef(fit)[1])
se <- sqrt(vcov(fit)[1, 1])
ph <- cox.zph(fit, transform = "km")$table["female", ]
values <- c(input = nrow(raw), excluded = nrow(raw) - nrow(d),
            n = fit$n, events = fit$nevent, hr = exp(beta),
            ci_low = exp(beta - 1.96 * se), ci_high = exp(beta + 1.96 * se),
            ph_chisq = ph[["chisq"]], ph_p = ph[["p"]])

days <- c(90, 180, 365)
for (group in c("male", "female")) {
    g <- d[d$female == as.integer(group == "female"), ]
    km <- survfit(Surv(time, event) ~ 1, data = g)
    s <- summary(km, times = days)
    stopifnot(identical(as.numeric(s$time), days))
    values[paste0(group, ".n")] <- km$n
    values[paste0(group, ".events")] <- sum(km$n.event)
    values[paste(group, "km", days, sep = ".")] <- s$surv
    values[paste(group, "risk", days, sep = ".")] <- s$n.risk
}
stopifnot(all(is.finite(values)))
write.csv(data.frame(metric = names(values), value = sprintf("%.17g", values)),
          args[1], row.names = FALSE, quote = FALSE)
writeLines(c(R.version.string, paste("survival", packageDescription("survival")$Version),
             paste("Matrix", packageDescription("Matrix")$Version)))
