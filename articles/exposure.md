# Exposure over time: from a water-sediment study to a mesocosm

A pesticide that reaches a pond or a ditch does not stay where it lands:
it degrades in the water and in the sediment, moves between them and
forms transformation products. Two kinds of studies describe this. In
the laboratory, water-sediment studies (OECD Test Guideline 308) follow
a radiolabelled substance and its metabolites in the water and in the
sediment for up to 100 days, as percentages of the applied
radioactivity. In mesocosms, the concentrations measured in the water
describe the exposure of the organisms during the experiment. This
vignette goes from the first to the second: the kinetic evaluation of a
water-sediment study following the FOCUS guidance on degradation
kinetics (FOCUS 2014), the exposure in mesocosms, also when each
treatment follows its own schedule of applications, and the expression
of the effects found in a mesocosm in the metrics of its measured
exposure.

``` r

library(cosmet)
```

## A water-sediment study

`water_sediment` is a simulated study of two systems, a river and a
pond, with two vessels per system sampled (and destroyed) at each of
nine times from 0 to 100 days. Each vessel gives the parent and its
metabolite M1 in the water and in the sediment, in percent of the
applied radioactivity. Values below the limit of detection (LOD, 0.3 %)
or of quantification (LOQ, 1 %) are `NA`, with `"<LOD"` or `"<LOQ"` in
the column `limit`. Being simulated, the true rates are known (see
[`?water_sediment`](https://stable-uv.github.io/cosmet/reference/water_sediment.md)),
which lets us check what the fits recover.

``` r

head(water_sediment)
#>   system day    vessel replicate substance compartment value limit lod loq
#> 1  river   0 river-0-A         A    parent       water 102.2  <NA> 0.3   1
#> 2  river   0 river-0-A         A    parent    sediment   0.0  <NA> 0.3   1
#> 3  river   0 river-0-A         A        M1       water   0.0  <NA> 0.3   1
#> 4  river   0 river-0-A         A        M1    sediment   0.0  <NA> 0.3   1
#> 5  river   0 river-0-B         B    parent       water  96.8  <NA> 0.3   1
#> 6  river   0 river-0-B         B    parent    sediment   0.0  <NA> 0.3   1
```

### Values below the limits

[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md)
reads the data as for a mesocosm: here there is a single treatment, no
control (`control = NULL`, `treatment_col = NULL`), and the vessels play
the role of the mesocosms. The columns `substance` and `compartment`
keep the parent and M1, and the water and the sediment, apart.

How the values below a limit are treated is a decision that changes the
results, so `below_limit` has no default when some values are marked.
The options are the rules of FOCUS (2014, section 6.1.4; `"focus"`):
half the LOD for a non-detect, the measured value or (LOQ + LOD) / 2
between the LOD and the LOQ, and the samples after the first non-detect
of a series left out unless a later one is quantified; or a fixed
substitution (`"half"` the limit, the `"limit"` itself or `"zero"`); or
leaving them out (`"omit"`); or treating them as censored
(`"censored"`), so that the fits use only the information that they lie
below the limit.

``` r

ws_river <- subset(water_sediment, system == "river")
table(ws_river$limit, ws_river$substance, useNA = "ifany")
#>       
#>        M1 parent
#>   <LOD  2      0
#>   <LOQ  5      2
#>   <NA> 29     34
ws <- meso_exposure(ws_river, control = NULL, applications = 0,
                    mesocosm_col = "vessel", time_col = "day", treatment_col = NULL,
                    substance_col = "substance", compartment_col = "compartment",
                    parent = "parent", unit = "% applied", limit_col = "limit",
                    lod_col = "lod", loq_col = "loq", below_limit = "focus")
ws
#> <meso_exposure>
#> 18 mesocosms, 72 values: 57 measured, 6 zero, 0 missing, 9 substituted
#> Substances: parent [parent], M1
#> Compartments: water, sediment
#> Values below a limit: FOCUS rules (LOD/2, (LOQ + LOD)/2, omitted after the first non-detect)
#> Treatments: treated; unit % applied
#> Sampling times: 0, 0.25, 1, 2, 7, 14, 30, 59, 100
#> Applications at time 0
#> Samples taken at an application time count as taken after it (no timing column)
```

In this study the marked values are few: early samples of M1, while it
forms, and the parent in the water at day 100. Their treatment changes
the fitted formation of M1 a little, and leaving them out changes it
most, because it removes the low values of the formation phase:

``` r

rules <- c("focus", "half", "zero", "omit", "censored")
m1 <- lapply(rules, function(rule) {
  e <- meso_exposure(ws_river, control = NULL, applications = 0,
                     mesocosm_col = "vessel", time_col = "day", treatment_col = NULL,
                     substance_col = "substance", compartment_col = "compartment",
                     parent = "parent", unit = "% applied", limit_col = "limit",
                     lod_col = "lod", loq_col = "loq", below_limit = rule)
  k <- fit_kinetics(e, models = "SFO", metabolite = "M1",
                    compartment = c("water", "sediment"))
  k$metabolites[c("ff", "dt50", "chi2_err")]
})
cbind(below_limit = rules, do.call(rbind, m1))
#>   below_limit        ff     dt50 chi2_err
#> 1       focus 0.8246630 22.62691 12.79411
#> 2        half 0.8230670 22.67886 12.73185
#> 3        zero 0.8175193 22.86269 12.64407
#> 4        omit 0.7942479 23.60504 11.49401
#> 5    censored 0.8176632 22.88878 11.51011
```

### The mass balance

With values in percent of the applied amount,
[`plot_mass_balance()`](https://stable-uv.github.io/cosmet/reference/plot_mass_balance.md)
stacks the mean amounts of each substance in each compartment at each
sampling time; the line is their sum. Here the sum falls with time
because the radioactivity that becomes other products, carbon dioxide or
bound residues is not in the data, as it would be in a complete study.

``` r

plot_mass_balance(ws, xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-6-1.png)

## Level P-I: one compartment at a time

FOCUS (2014, chapter 10) evaluates water-sediment studies in levels. At
Level P-I, the parent is fitted in the whole system (water plus
sediment), which gives its degradation, and in the water column, which
gives its dissipation from the water.
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
fits the parent models of FOCUS: single first-order (SFO), first-order
multi-compartment (FOMC), double first-order in parallel (DFOP) and
hockey-stick (HS). Giving two compartments adds them up per vessel.

``` r

sys <- fit_kinetics(ws, models = c("SFO", "FOMC", "DFOP"),
                    compartment = c("water", "sediment"))
sys
#> <meso_kinetics>
#> parent in water + sediment; models SFO, FOMC, DFOP; one fit per treatment and application period
#> 
#> treated period 1 (application at 0)
#>  model chi2 err % t-test p DT50 (d)          DT90 (d) DT50 for modelling (d)
#>  SFO   5.55       1.1e-10  20.5 [17.7, 23.9] 68.3     20.5                  
#>  FOMC  3.89       -        17.5 [14.9, 20.5] 96.8     29.1                  
#>  DFOP  3.27       0.028    18.6 [16.1, 21.4] 78.7     23.7                  
#> 
#> Intervals: 95 %; chi2 error acceptable below 15 % (FOCUS guidance)
```

FOCUS judges a fit by the chi-square error, the smallest measurement
error (in percent of the mean observation) that would make the
deviations acceptable at the 5 % level; below 15 % is the usual guidance
for the parent (FOCUS 2014, section 7.1.2.1). It also asks for a visual
check of the fit and of its residuals, and for rate constants
significantly above zero (one-sided t-test).

``` r

plot_kinetics(sys, xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-8-1.png)

``` r

plot_kinetics(sys, show = "residuals", xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-8-2.png)

All three models pass the chi-square criterion, but the residuals of SFO
show a pattern: it overestimates the values around day 14 and
underestimates the later ones, because the decline slows down with time.
The whole system is made of two compartments with different degradation
rates, so its decline is bi-phasic. DFOP describes it best, with both
rate constants above zero (p = 0.028). For modelling, FOCUS then uses
the half-life of an SFO decline with the same DT90 (DT90 / 3.32,
`DT50 for modelling`), or that of the slow phase (`dt50_k2`; FOCUS 2014,
section 7.1.2.1).

The water column alone gives a much shorter DT50, because the parent
leaves the water both by degradation and by moving into the sediment.
This dissipation DT50 describes the exposure of organisms in the water,
not the degradation of the substance:

``` r

water <- fit_kinetics(ws, models = "SFO", compartment = "water")
water$endpoints[c("model", "dt50", "dt50_lower", "dt50_upper", "chi2_err")]
#>   model     dt50 dt50_lower dt50_upper chi2_err
#> 1   SFO 5.338221   4.732524   6.021438 4.632635
```

## Level P-II: degradation in the water and in the sediment

To separate degradation from transfer, Level P-II fits the parent in the
water and in the sediment at once with a two-compartment model:
first-order degradation in each compartment and first-order transfer
between them (FOCUS 2014, Box 10-2).
[`fit_water_sediment()`](https://stable-uv.github.io/cosmet/reference/fit_water_sediment.md)
solves it analytically.

``` r

p2 <- fit_water_sediment(ws)
p2
#> <meso_water_sediment>
#> parent in water and sediment; two-compartment model (FOCUS Level P-II), with back transfer
#> 
#> treated period 1 (application at 0)
#>  endpoint                      value                        
#>  DegT50 water                  12.2 [9.87, 15] d            
#>  DegT50 sediment               34.2 [23.3, 50.1] d          
#>  DT50 whole system             17.5 [15, 20.5] d            
#>  DT90 whole system             85.7 d                       
#>  DT50 disappearance from water 5.23 [4.77, 5.73] d          
#>  Largest amount in sediment    38.8 (38.8 % of M0) at 15.4 d
#> chi2 error: water 4.57 %, sediment 2.66 %; t-test of the degradation rates: p = 4.7e-06; back transfer: p = 0.095
#> Largest correlation between the estimates of the rates: 0.768
```

The degradation half-lives (DegT50) are close to the true values of the
simulation, 11.6 days in the water and 34.7 in the sediment. The fit
also gives the DT50 of the whole system and of the disappearance from
the water, and the largest amount in the sediment, which matters for
organisms that live in it. FOCUS (2014, section 10.3) accepts the DegT50
when both degradation rates differ from zero (t-test, p \< 0.10 in
water-sediment studies) and, for the sediment, when the back transfer to
the water does too: here it does, but only just (p = 0.095). The
correlation between the estimates of the rates tells how well the data
separate degradation from transfer; values close to 1 mean that they do
not.

``` r

plot_kinetics(p2, xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-11-1.png)

## Metabolites

With `metabolite`,
[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
fits the parent and one metabolite together (SFO-SFO): the parent
degrades with rate $`k_P`$, a fraction $`f\!f`$ of what degrades forms
the metabolite, and the metabolite degrades with rate $`k_M`$. The fit
gives the formation fraction, the DT50 of the metabolite and the time
and size of its largest amount:

``` r

met <- fit_kinetics(ws, models = "SFO", metabolite = "M1",
                    compartment = c("water", "sediment"))
met
#> <meso_kinetics>
#> parent in water + sediment; model SFO-SFO with metabolite M1; one fit per treatment and application period
#> 
#> treated period 1 (application at 0)
#>  model   chi2 err % t-test p DT50 (d)          DT90 (d) DT50 for modelling (d)
#>  SFO-SFO 5.55       <2e-16   20.5 [18.2, 23.1] 68.1     20.5                  
#> 
#> Metabolite M1:
#>  group            ff                   DT50          t max max  chi2 err %
#>  treated period 1 0.825 [0.531, 0.951] 22.6 [16, 32] 31.1  30.8 12.8      
#> 
#> Intervals: 95 %; chi2 error acceptable below 15 % (FOCUS guidance)
```

``` r

plot_kinetics(met, xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-13-1.png)

M1 passes the chi-square criterion (12.8 %), but the curve overshoots
its peak and then falls faster than the data: in the simulation, M1
forms in the water and in the sediment and moves between them, which a
single compartment cannot describe. The exposure of organisms to the
metabolite is summarised, as for the parent, by time-weighted averages
over the same windows, from the measured values or from a fitted curve:

``` r

twa_m1 <- calc_twa(ws, windows = c(7, 21, 28), substance = "M1", compartment = "water")
twa_m1[c("window", "twa", "status")]
#>   window       twa status
#> 1      7  8.578571     ok
#> 2     21 12.750670     ok
#> 3     28 12.549330     ok
```

## Models beyond cosmet: mkin

cosmet fits the models with an analytic solution: the parent models,
SFO-SFO with one metabolite and the two-compartment model of Level P-II.
Networks of several metabolites, each in the water and the sediment, are
systems of differential equations, and the ‘mkin’ package (Ranke 2025)
fits them.
[`to_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
converts the data into its format, and
[`from_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
brings the fit back: endpoints, chi-square errors, formation fractions
and curves, which
[`plot_kinetics()`](https://stable-uv.github.io/cosmet/reference/plot_kinetics.md)
draws.

``` r

md <- to_mkin(ws)
head(md)
#>       name time value
#> 1 parent_w 0.00 102.2
#> 2 parent_w 0.00  96.8
#> 3 parent_w 0.25 105.3
#> 4 parent_w 0.25  97.6
#> 5 parent_w 1.00  86.7
#> 6 parent_w 1.00  80.4
m <- mkin::mkinmod(
  parent_w = mkin::mkinsub("SFO", c("parent_s", "M1_w")),
  parent_s = mkin::mkinsub("SFO", c("parent_w", "M1_s")),
  M1_w = mkin::mkinsub("SFO", "M1_s"),
  M1_s = mkin::mkinsub("SFO", "M1_w"), quiet = TRUE
)
# mkin leaves out values of zero (here, the sediment and M1 at day 0)
f <- mkin::mkinfit(m, md[md$value > 0, ], quiet = TRUE)
res <- from_mkin(f, data = md)
res
#> <meso_mkin>
#> mkin fit of 4 variables (parent_w, parent_s, M1_w, M1_s); treatment treated, period 1
#>  variable substance compartment DT50 (d) DT90 (d) chi2 err %
#>  parent_w parent    water       5.15     17.1     4.57      
#>  parent_s parent    sediment    24.2     80.3     2.63      
#>  M1_w     M1        water       11       36.5     2.89      
#>  M1_s     M1        sediment    28.1     93.4     3.24      
#> 
#> Formation fractions:
#>   parent_w -> parent_s: 0.577
#>   parent_w -> M1_w: 0.304
#>   parent_s -> parent_w: 0.29
#>   parent_s -> M1_s: 0.2
#>   M1_w -> M1_s: 0.796
#>   M1_s -> M1_w: 0.319
```

``` r

plot_kinetics(res, xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-16-1.png)

The DT50 of the parent in the water and in the sediment that mkin
reports are those of the total loss from each compartment, degradation
and transfer together; the formation fractions split that loss between
the sediment (or the water) and M1.

### A real study

mkin includes data from real water-sediment studies, used by the German
Environment Agency to validate kinetic software (Ranke 2014).
[`from_mkin()`](https://stable-uv.github.io/cosmet/reference/to_mkin.md)
turns them into a data frame for
[`meso_exposure()`](https://stable-uv.github.io/cosmet/reference/meso_exposure.md):

``` r

uba <- from_mkin(mkin::test_data_from_UBA_2014[[1]])
river <- meso_exposure(uba, control = NULL, applications = 0, mesocosm_col = NULL,
                       treatment_col = NULL, time_col = "time",
                       substance_col = "substance", compartment_col = "compartment",
                       parent = "parent", unit = "% applied")
fit_water_sediment(river)
#> <meso_water_sediment>
#> parent in water and sediment; two-compartment model (FOCUS Level P-II), with back transfer
#> 
#> treated period 1 (application at 0)
#>  endpoint                      value                        
#>  DegT50 water                  1.92 d                       
#>  DegT50 sediment               Inf d                        
#>  DT50 whole system             2.07 d                       
#>  DT90 whole system             11.7 d                       
#>  DT50 disappearance from water 1.67 d                       
#>  Largest amount in sediment    9.67 (10.1 % of M0) at 5.25 d
#> chi2 error: water 6.38 %, sediment 20.9 %; t-test of the degradation rates: p = NA; back transfer: p = NA
#> Note (no_uncertainty): k_sediment at the bound of 0 (not identifiable from these data); no residual degrees of freedom or a singular fit: no intervals
fit_water_sediment(river, back_transfer = FALSE)
#> <meso_water_sediment>
#> parent in water and sediment; two-compartment model (FOCUS Level P-II), without back transfer
#> 
#> treated period 1 (application at 0)
#>  endpoint                      value                        
#>  DegT50 water                  1.92 [1.59, 2.33] d          
#>  DegT50 sediment               14.9 [3.48, 63.5] d          
#>  DT50 whole system             2.03 [1.65, 2.5] d           
#>  DT90 whole system             10.2 d                       
#>  DT50 disappearance from water 1.68 [1.44, 1.97] d          
#>  Largest amount in sediment    9.05 (9.44 % of M0) at 5.97 d
#> chi2 error: water 7.42 %, sediment 16.2 %; t-test of the degradation rates: p = 0.082
#> Largest correlation between the estimates of the rates: 0.712
```

In this river study the parent leaves the water within days and only
about 10 % of the applied amount reaches the sediment. With back
transfer, the fit attributes all the loss from the sediment to the
transfer back to the water and none to degradation; without it, the
sediment DegT50 is very uncertain, and in both fits the chi-square error
of the sediment is above 15 %. The water DegT50 is well defined; how
fast the parent degrades in the sediment is not.

## From the laboratory to the mesocosm

In a mesocosm only the water is usually measured, and its concentrations
fall by degradation, by transfer to the sediment and to plants, and by
volatilisation together: a mesocosm DT50 is a dissipation DT50, like
that of the water column at Level P-I, not a DegT50. `azoxy_exposure`
holds the azoxystrobin measured in the mesocosms of Amador et
al. (2024), applied on days 0 and 14:

``` r

expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
e <- meso_exposure(expo, control = "0", applications = c(0, 14),
                   mesocosm_col = "mesocosm", time_col = "day",
                   treatment_col = "concentration", concentration_col = "concentration",
                   value_col = "azoxystrobin", timing_col = "timing", unit = "µg/L")
k <- fit_kinetics(e, models = "SFO")
k$endpoints[c("treatment", "period", "dt50", "dt50_lower", "dt50_upper", "chi2_err")]
#>   treatment period      dt50 dt50_lower dt50_upper  chi2_err
#> 1         2      1 12.350666  10.040932   15.19171 2.1094972
#> 2         2      2 15.329238  10.950165   21.45954 6.1869784
#> 3        20      1  9.008277   6.421985   12.63613 1.1797151
#> 4        20      2 13.331351   9.360240   18.98722 0.6181447
#> 5       200      1 10.180184   8.104104   12.78811 5.8472489
#> 6       200      2  9.926201   6.932323   14.21305 3.0097606
```

[`fit_kinetics()`](https://stable-uv.github.io/cosmet/reference/fit_kinetics.md)
fits each treatment and application period separately, as
`fit_dissipation(method = "nonlinear")` does, and adds the FOCUS checks.
With three sampling times per application, only SFO leaves a degree of
freedom for the chi-square test; FOMC or DFOP would need more sampling
times.

### A schedule for each treatment

A single application is `applications = 0` (or its time). When the
treatments differ in the number, the timing or the dose of the
applications, `applications` takes a data frame with one row per
treatment and application, with its time and the nominal concentration
that it adds. In this simulated example, one treatment receives a single
pulse of 20 µg/L and another four weekly pulses of 5 µg/L:

``` r

schedule <- data.frame(treatment = c("single", rep("weekly", 4)),
                       time = c(0, 0, 7, 14, 21), nominal = c(20, 5, 5, 5, 5))
# Concentrations that add up the doses and halve every 7 days, with a
# measurement error of about 5 %
conc_at <- function(treatment, time) {
  s <- schedule[schedule$treatment == treatment & schedule$time <= time, ]
  sum(s$nominal * exp(-log(2) / 7 * (time - s$time)))
}
set.seed(1)
pulses <- expand.grid(time = c(0, 3, 7, 10, 14, 17, 21, 24, 28),
                      mesocosm = c("C1", "C2", "S1", "S2", "W1", "W2"),
                      stringsAsFactors = FALSE)
pulses$treatment <- c(C = "control", S = "single", W = "weekly")[substr(pulses$mesocosm, 1, 1)]
pulses$nominal <- c(control = 0, single = 20, weekly = 5)[pulses$treatment]
pulses$value <- mapply(conc_at, pulses$treatment, pulses$time) *
  exp(rnorm(nrow(pulses), sd = 0.05))
pulses$value[pulses$treatment == "control"] <- NA

p <- meso_exposure(pulses, control = "control", applications = schedule,
                   concentration_col = "nominal", unit = "µg/L")
p
#> <meso_exposure>
#> 6 mesocosms, 54 samples: 36 measured, 0 zero, 18 missing
#> Treatments: control (0) [control], weekly (5), single (20); unit µg/L
#> Sampling times: 0, 3, 7, 10, 14, 17, 21, 24, 28
#> Applications per treatment, time (nominal):
#>   weekly: 0 (5), 7 (5), 14 (5), 21 (5)
#>   single: 0 (20)
#> Samples taken at an application time count as taken after it (no timing column)
dis_p <- fit_dissipation(p, k_by = "series")
dis_p
#> <meso_dissipation>
#> First-order dissipation: log-linear regression of ln C; one rate constant for all the applications; one fit per treatment
#> 95% confidence intervals (Wald, parameter uncertainty only; those of k in $estimates); k per d, DT50 and DT90 in d
#>  treatment        period n  C0 (% nominal) k     DT50 DT50 CI      DT90 status
#>  weekly (5 µg/L)  1       4 4.99 (100%)    0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  weekly (5 µg/L)  2       4 7.8 (156%)     0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  weekly (5 µg/L)  3       4 8.91 (178%)    0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  weekly (5 µg/L)  4       6 9.47 (189%)    0.104 6.66 [6.23, 7.15] 22.1 ok    
#>  single (20 µg/L) 1      18 20.3 (102%)    0.1   6.92 [6.75, 7.1]  23   ok
```

Each treatment follows its own schedule: its periods, fits, windows
(which start at its first application) and the dashed lines of the plot.
The weekly pulses build up to almost twice the nominal concentration.
Here the samples of the application days were taken after the
applications, and none right before them, so the trapezoidal rule cannot
interpolate up to each application and the time-weighted averages come
from the fitted curves:

``` r

calc_twa(p, windows = c(7, 28), method = "model", fit = dis_p)[
  c("treatment", "window", "twa", "twa_pct_nominal", "status")]
#>   treatment window       twa twa_pct_nominal status
#> 1    weekly      7  3.542055        70.84109     ok
#> 2    weekly     28  5.533129       110.66258     ok
#> 3    single      7 14.597363        72.98682     ok
#> 4    single     28  6.803065        34.01532     ok
```

``` r

plot_exposure(p, fit = dis_p, xlab = "Day")
```

![](exposure_files/figure-html/unnamed-chunk-21-1.png)

### A NOEC in the metrics of exposure

The effects of the experiment are summarised as no-observed-effect
concentrations (NOEC) expressed as nominal concentrations. With a
measured exposure, the same NOEC can be expressed as the initial or the
largest measured concentration, or as a time-weighted average over a
window. Which one fits depends on the effect: peak concentrations for
effects that follow a short exposure, time-weighted averages for those
that build up with it (the ecotoxicologically relevant concentration of
EFSA 2013).
[`express_noec()`](https://stable-uv.github.io/cosmet/reference/express_noec.md)
gives them all, for the NOECs of
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)
or for nominal concentrations:

``` r

ex20 <- express_noec(e, noec = 20)
ex20[c("metric", "window", "value", "label", "pct_nominal")]
#>    metric window    value label pct_nominal
#> 1 nominal     NA 20.00000    20   100.00000
#> 2 initial     NA 20.39862  20.4   101.99312
#> 3 maximum     NA 20.39862  20.4   101.99312
#> 4     twa      7 16.02023    16    80.10117
#> 5     twa     21 14.21255  14.2    71.06277
#> 6     twa     28 13.91251  13.9    69.56255
```

For the NOECs of the macroinvertebrates (here those of the taxa selected
by
[`derive_noec()`](https://stable-uv.github.io/cosmet/reference/derive_noec.md)),
a NOEC below the lowest concentration keeps its `<`:

``` r

macro <- subset(azoxy, community == "macroinvertebrates" &
                  habitat == "eutrophic_lake")
d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
               time_col = "day", treatment_col = "concentration",
               concentration_col = "concentration", value_col = "abundance",
               unit = "individuals/sample")
noec <- derive_noec(test_control(transform_response(d, A = 2), method = "dunnett"),
                    pre_times = -7)
ex <- express_noec(e, noec, selected = TRUE, windows = 21)
head(ex[c("taxon", "time", "noec_label", "metric", "window", "label")], 8)
#>      taxon time noec_label  metric window label
#> 1 Caenidae   21          2 nominal     NA     2
#> 2 Caenidae   21          2 initial     NA  1.97
#> 3 Caenidae   21          2 maximum     NA  2.58
#> 4 Caenidae   21          2     twa     21  1.65
#> 5   Cloeon   35         <2 nominal     NA    <2
#> 6   Cloeon   35         <2 initial     NA <1.97
#> 7   Cloeon   35         <2 maximum     NA <2.58
#> 8   Cloeon   35         <2     twa     21 <1.65
```

Azoxystrobin dissipated with DT50 of 9 to 15 days, so the 21-day
time-weighted average was 71 % of the nominal concentration: a NOEC of
20 µg/L nominal is a NOEC of 14.2 µg/L as a 21-day average. The exposure
assessment must then be compared with the NOEC in the same metric.

## References

Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
fungicide azoxystrobin in two habitats representative of Mediterranean
coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267,
106828. <https://doi.org/10.1016/j.aquatox.2023.106828>

EFSA Panel on Plant Protection Products and their Residues (2013).
Guidance on tiered risk assessment for plant protection products for
aquatic organisms in edge-of-field surface waters. *EFSA Journal* 11(7),
3290. <https://doi.org/10.2903/j.efsa.2013.3290>

FOCUS (2014). *Generic guidance for estimating persistence and
degradation kinetics from environmental fate studies on pesticides in EU
registration*, version 1.1 (18 December 2014). Update of the report of
the FOCUS Work Group on Degradation Kinetics, EC document reference
Sanco/10058/2005 version 2.0 (2006).

OECD (2002). *Test No. 308: Aerobic and Anaerobic Transformation in
Aquatic Sediment Systems*. OECD Guidelines for the Testing of Chemicals,
Section 3. OECD Publishing, Paris.
<https://doi.org/10.1787/9789264070523-en>

Ranke J (2014). *Prüfung und Validierung von Modellierungssoftware als
Alternative zu ModelMaker 4.0*. Umweltbundesamt, Projektnummer 27452.

Ranke J (2025). mkin: Kinetic Evaluation of Chemical Degradation Data. R
package. <https://CRAN.R-project.org/package=mkin>
