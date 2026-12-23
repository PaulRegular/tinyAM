# West Greenland inshore cod

The [2026 SAM fit](https://stockassessment.org/datadisk/stockassessment/userdirs/user3/NWWG26_N-WISC_v1/run/model.RData) matches all 26 annual estimates of SSB, recruitment and Fbar in the [assessment](https://doi.org/10.17895/ices.pub.32414577). Use N-WISC only, with the gillnet survey at 0.55. The earlier object named in the report lacks the last assessment year. The southern component is outside the analytical assessment.

The first default-start fit allowed independent survival deviations. Its estimated SD was 0.00017, with optimizer code 0 and maximum absolute gradient 0.000117. The Hessian was not positive definite. The registered preliminary fit omits this variance component and uses the same observations and default starts. It retains the recruitment break after 2010 and zero fishing mortality at age 2, an age 10+ group and shared F for ages 9–10+. The F process uses one SD in place of three. The survey residuals are correlated within each survey. No catch is imputed for 2001.

Fitted SAM weights are fixed when computing biomass. Both models thus use the same weights and maturity. Uncertainty about weights is excluded from the translation. Fixed M is an input check. The F comparison uses common age groups and abundance-weighted means. ICES also reports a native arithmetic mean.
