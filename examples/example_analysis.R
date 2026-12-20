# Entirely fictional data; demonstrates methods, not study findings.
# Run from repository root. No private configuration or workbook needed.
library(dplyr)
library(tidyr)
library(tibble)
library(lme4)
source("analysis/04_model_helpers.R")
set.seed(2026)
d <- read.csv("examples/synthetic_example.csv",stringsAsFactors=FALSE) %>% mutate(risk_group=factor(risk_group,levels=c("Green","Yellow","Red")),initial_plan=factor(pre_decision,levels=1:4,labels=c("Discharge","Repeat ultrasound","Diuretic renogram","Surgical referral")),changed=as.integer(post_decision!=pre_decision),escalation=as.integer(post_decision>pre_decision),hsi_prob_10=prediction_number/.10)
stopifnot(!anyDuplicated(d[c("clinician_id","presentation_id")]),all(grepl("^SYN_",d$presentation_id)))
print(d %>% count(risk_group,pre_decision,post_decision) %>% complete(risk_group,pre_decision=1:4,post_decision=1:4,fill=list(n=0L)) %>% group_by(risk_group,pre_decision) %>% mutate(row_percent=100*n/sum(n)),n=Inf)
# Demonstration of the independent two-way cluster bootstrap, fewer draws than study.
ci <- as.integer(factor(d$clinician_id)); pi <- as.integer(factor(d$presentation_id))
nc <- max(ci); np <- max(pi)
boot_change <- replicate(200,{w <- tabulate(sample.int(nc,nc,TRUE),nc)[ci]*tabulate(sample.int(np,np,TRUE),np)[pi]; weighted.mean(d$changed,w)})
print(100*c(revision=mean(d$changed),quantile(boot_change,c(.025,.975))))
# Eligible escalation population.
e <- d %>% filter(pre_decision<4) %>% droplevels()
linear <- fit_glmm(escalation ~ hsi_prob_10+initial_plan+(1|clinician_id)+(1|presentation_id),e)
print(wald(linear,"hsi_prob_10"))
cat_model <- fit_glmm(escalation ~ risk_group+initial_plan+(1|clinician_id)+(1|presentation_id),e)
print(audit_probabilities(cat_model,"Synthetic escalation"))
# 10 draws illustrate the bootstrap API only; too few for a reliable CI.
b <- bootMer(cat_model,FUN=bootstrap_statistic_diagnostic,nsim=10,type="parametric",use.u=FALSE)
print(b$t)
message("Synthetic example complete; no values are study results. Review convergence diagnostics.")
