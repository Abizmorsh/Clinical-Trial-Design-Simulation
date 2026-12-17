/* Entirely synthetic trial. Run from SAS Studio / SAS 9.4.
   Set root to the path of your local cloned repository. */
%let root=.;
data trial;
    infile "&root/data/synthetic_trial.csv" dsd dlm=',' firstobs=2 truncover;
    input id arm entry_month time_month event;
    label arm="Randomized arm: 0 control, 1 treatment"
          time_month="Months from randomization"
          event="Synthetic progression/death event";
run;
proc freq data=trial;
    tables arm*event / missing;
run;
/* Kaplan–Meier and log-rank test. Censoring indicator = 0. */
ods graphics on;
proc lifetest data=trial plots=survival(atrisk);
    time time_month*event(0);
    strata arm / test=logrank;
run;
/* Binary treatment coefficient corresponds to treatment vs control HR. */
proc phreg data=trial;
    model time_month*event(0)=arm / ties=breslow risklimits;
    hazardratio arm / cl=wald;
run;
ods graphics off;
/* Compare HR, log-rank p and confidence interval to results/example_analysis.csv.
   No SAS execution is claimed by this repository. */
