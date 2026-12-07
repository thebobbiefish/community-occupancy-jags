# Sharing strength across species

I am Bobbie J Suarez, a quantitative ecologist. For my MS thesis at the University of Hawaiʻi at Hilo I worked with reef-fish diver surveys from NOAA's Coral Reef Ecosystem Program (CREP). A diver can swim past a fish that was there. Some species, including many squirrelfishes and soldierfishes (family Holocentridae), turn up at only a handful of sites. A model fit to one of those species on its own has very little to go on.

This repository is a self-contained demonstration of the model I use for that problem: a Bayesian hierarchical community occupancy model. Species are analyzed together. Each species keeps its own occupancy and its own detection, and those species values are tied to a shared community distribution. Species with a lot of data mostly determine their own estimates. Species with little data borrow strength from the rest of the community.

The surveys in this repository are simulated. I wrote the simulator so the demo can be shared and rerun without a survey database. There are no real site names, no coordinates, and no thesis estimates in these files. The design is in the same spirit as the Holocentridae analysis: ten species, a few hundred sites, two surveys at each site, a mix of common and rare species, and detection well below one. Because I simulated the data, I know the occupancy that generated each species, and I can show where the community model recovers it and where a single-species model falls apart.

The R, JAGS, Markdown, and text files use Windows line endings (CRLF), so they open cleanly in Notepad++.

## Occupancy, in plain words

A survey records whether a species was seen. A zero on the datasheet has two explanations. The species was absent, or it was present and the diver missed it. Those are different, and a single visit cannot separate them.

An occupancy model splits the problem in two.

- **Occupancy** is the probability the species is present at a site. I write it as psi.
- **Detection** is the probability the diver records the species on one survey if it is present. I write it as p.

I use two surveys at each site. The species is treated as either present for both surveys or absent for both. It does not arrive or leave between them. If I see it on either survey, it was present, and a miss on the other survey tells me about detection. If I miss it twice, both explanations stay open: absent, or present and missed twice. The model adds those two possibilities instead of treating a non-detection as a true absence.

In the simulation, occupancy depends on depth and on a relief score (a stand-in for how much structure the site has). Detection depends on visibility and current. I standardize each covariate, subtracting its mean and dividing by its standard deviation, so a slope is the change in log-odds for a one-standard-deviation step, and the species intercept is the value at average conditions.

## What a community model adds

A single-species model stops there. One species, its own occupancy, its own detection, its own slopes.

A community model fits every species at once and treats the species values as draws from a shared distribution. That distribution has a center and a width. The center and the width are **hyperparameters**: parameters that describe the distribution of the other parameters. How far a given species sits from the center is its **random effect**.

In the JAGS file I write a species occupancy intercept as

```
a0[k] <- mu.a0 + sd.a0 * e.a0[k]
```

`mu.a0` is the community mean intercept, on the log-odds scale. `sd.a0` is the spread of species around that mean. `e.a0[k]` is a standard normal draw for species k, the random effect. The same pattern is used for detection and for every covariate slope. Writing it as "mean + spread times a standard normal" is the same statement as "the species value comes from a normal distribution," and it is a stable way to sample the model when some species were rarely seen.

Occupancy at average depth and relief is `psi0[k] = ilogit(a0[k])`. That is the number I compare with the simulation truth.

The priors are weak, so the data can move the estimates. The community mean intercepts have a logistic prior that is flat between 0 and 1 on the probability scale: before seeing the data, an average species is equally likely to be anywhere from almost never present to almost always present. Slopes have a normal prior centered at 0 with a standard deviation of 2.5, which is wide on the log-odds scale. The spreads have a half-normal prior (a normal distribution with standard deviation 1, kept positive).

## Why pooling helps

This kind of sharing is called partial pooling.

A species seen at more than a hundred sites mostly speaks for itself. The community distribution tugs it only a little. A species seen at fewer than ten sites has a wide range of occupancy values that could have produced those few records. In a single-species fit the estimate can sit far from the truth, and the interval can run across most of the range from 0 to 1. In the community model that species is pulled toward the other species, and the interval shrinks to something you can use.

Pooling is a compromise. If a rare species really is unlike the others, the shared distribution pulls it toward the group. The gain is a stable estimate, with an interval that reflects how little data that species contributed, instead of an unstable estimate from a handful of sightings.

The same idea is why community occupancy models were built in the first place. Dorazio and Royle (2005) and Zipkin, DeWan, and Royle (2009) showed that sharing information across species improves occupancy estimates for species that are rarely detected. The two-survey likelihood itself is the occupancy model of MacKenzie et al. (2002). Kéry and Royle (2016) walk through hierarchical occupancy models, including community models, in JAGS.

## What I simulated

`R/simulate_data.R` builds the dataset from scratch. The seed is 2026, so a fresh run rebuilds the same sites.

- 250 sites, named `site_001` through `site_250`.
- 10 species, `sp01` through `sp10`. Species 1 is the most common. Species 10 is the rarest. I also made the rarer species harder to detect, which is the difficult case: a few sightings can mean a rare species or a shy one.
- 2 surveys at each site. The data stored for the model are the number of detections, 0, 1, or 2.
- Occupancy declines with depth and increases with relief. Detection increases with visibility and declines with current. Those signs are choices I put in the simulator so the forest plot has a known answer.

I call a species common when its occupancy at average conditions is at least 0.40, uncommon from 0.15 up to 0.40, and rare below 0.15. In the committed simulation that runs from about 0.70 down to about 0.04, and from 128 sites with a detection down to 7.

## How to run

You need R, [JAGS](https://mcmc-jags.sourceforge.io/), and the R packages `rjags` and `coda`.

On Ubuntu:

```bash
sudo apt-get install r-base jags r-cran-rjags r-cran-coda
```

Or, once JAGS and R are installed, from an R session:

```r
install.packages(c("rjags", "coda"))
```

From the repository root:

```bash
Rscript R/run_demo.R
```

The script simulates the data, fits the community model and ten single-species models, writes tables under `output/`, and writes the figures under `figures/`. The run that produced the committed figures took 6.5 minutes.

The sampler settings are the first block of `R/run_demo.R`. Change them there.

## Settings I use for a real analysis

The demo is shorter than a real run, so it finishes on a laptop. For the Holocentridae model I use three chains and:

| Setting | Demo | Full analysis |
| --- | --- | --- |
| Adaptation iterations | 1000 | 1000 |
| Burn-in iterations | 2000 | 5000 |
| Sampling iterations | 4000 | 10000 |
| Thinning | 2 | 10 |
| Draws kept per chain | 2000 | 1000 |

`ITER` in the script is the number of iterations JAGS runs during sampling. The number kept is `ITER / THIN`.

If the largest R-hat on a full run is still above 1.05, I continue for up to two extra rounds. Each extra round replaces the samples. It does not paste them onto the earlier draws. The first extra round uses twice the iterations and twice the thinning (20000 iterations, thin 20). The second uses 40000 iterations and thin 40. The demo does not run those extra rounds. If you lengthen the demo and want the same rule, that block in `R/run_demo.R` is the place to add it.

Starting values for the community intercepts are drawn with `set.seed(11)`. The three chains use different JAGS generators: Wichmann-Hill with seed 11001, Marsaglia-Multicarry with seed 11002, and Super-Duper with seed 11003.

## What the sampler is doing

JAGS draws a long sequence of parameter values from the posterior distribution: the values that make sense once the model and the data are combined. One sequence is a chain. I run three chains from different starting values.

The first iterations are adaptation and burn-in. The chains are still wandering toward the posterior, so I discard them. After that I keep every second draw. Thinning leaves a shorter series that is less repetitive.

Two checks tell me whether the kept draws are usable.

- **R-hat** compares the three chains. Values near 1 mean the chains settled on the same distribution. I treat a value above 1.05 as a sign the run is still too short.
- **Effective sample size** says how many independent draws the kept samples are worth, once I account for the fact that one draw looks like the next. A few hundred or more is a comfortable place for the estimates I report here. A small effective sample size means the median and the interval can still wobble if I run the sampler again.

A **credible interval** is the posterior's central range. The 95% intervals in the figures run from the 2.5% point of the kept draws to the 97.5% point. I summarize each parameter by the median of those draws.

## Repository layout

| Path | What it is |
| --- | --- |
| `R/run_demo.R` | Runs the whole demo. Sampler settings are at the top. |
| `R/simulate_data.R` | Builds the simulated sites, detections, and known truth. |
| `R/fit_models.R` | Fits three JAGS chains and summarizes the draws. |
| `R/make_figures.R` | Draws the figures. |
| `models/community_occupancy.jags` | Community model: hyperparameters, species random effects, two-survey likelihood. |
| `models/single_species_occupancy.jags` | The same likelihood for one species, with nothing shared. |
| `data/` | Simulated sites, detection histories, and the values used to generate them. |
| `figures/` | Figures from the committed demo run. |
| `output/` | Tables of estimates, R-hat, effective sample size, and a plain-language summary. |

`output/demo_summary.txt` restates the numeric results in sentences. `output/run_meta.csv` records the seeds and the sampler settings that produced them.

## The figures

The colors are blue and orange (Okabe-Ito), which stay distinct for the common forms of color blindness. Truth is marked in black as well as by shape, so the comparison does not depend on color alone.

### Detection is incomplete

![A species is seen at fewer sites than it occupies](figures/naive_occupancy.png)

Each row is one simulated species. The orange circle is the fraction of sites where that species was recorded at least once. The black tick is the occupancy I used to generate the data. The circle sits to the left of the tick because divers miss fish that are present. For sp01 the species was seen at 51% of sites and the simulated occupancy was 0.70. For sp10 those two numbers are 0.03 and 0.04. Treating the detection frequency as if it were occupancy understates presence for every species.

### Community estimates against the truth

![Community-model occupancy against the simulated truth](figures/occupancy_vs_truth.png)

Each point is the community model's posterior median for occupancy at average depth and relief. The line is the 95% credible interval. The dashed line is where the estimate equals the simulated truth. The community interval covered the simulated occupancy for all ten species. For the common species the medians sit close to the line. For sp10, seen at 7 sites, the median was 0.04, the same value I used in the simulation, and the interval ran from 0.02 to 0.18.

### Community covariate effects

![Forest plot of community covariate effects](figures/community_effects_forest.png)

These are the community mean slopes, in log-odds per one standard deviation of the covariate. Circles and blue lines are the posterior median and 95% interval. Orange diamonds are the values I used to simulate the data. Depth and current were built in as negative effects. Relief and visibility were built in as positive effects. The intervals cover those values and sit on the same side of zero.

### Where single-species models fail

![Community intervals beside single-species intervals](figures/community_vs_single_species.png)

Blue circles are the community model. Orange triangles are a separate occupancy model for that species alone, with the same likelihood and the same kind of prior, and with no information from the other species. Black ticks are the simulated occupancy. The right-hand labels are the number of sites with at least one detection.

For species seen at a few dozen sites or more, the two intervals sit in the same place. The gap opens for the rare species. sp09 was seen at 8 sites. Its single-species interval ran from 0.01 to 0.41. The community interval ran from 0.01 to 0.09 and still covered the simulated occupancy of 0.08. sp10 was seen at 7 sites. The single-species median was 0.35, and the interval ran from 0.05 to 0.90, which misses the simulated occupancy of 0.04. The community median was 0.04, with an interval from 0.02 to 0.18.

Across the three rare species, the average absolute error of the median was 0.02 for the community model and 0.12 for the single-species models. The average 95% interval was 0.13 wide for the community model and 0.48 wide for the single-species models. The single-species interval also missed sp02 by a small margin at its lower end (simulated occupancy 0.53, interval starting at 0.54). The community interval covered every species.

### Did the chains settle?

![R-hat and effective sample size](figures/convergence.png)

The top row is the community means, spreads, and covariate effects. The bottom row is species occupancy, community model in blue and single-species model in orange. Every R-hat in this run was below 1.05. The largest was 1.025, for sp10's community occupancy. The covariate effects had effective sample sizes from about 1,300 to about 2,000. Species occupancy was in the same range for most species, and about 600 for sp10 in the community model.

The slowest parameter was the community occupancy mean, with an effective sample size of about 110 and an R-hat of 1.02. Ten species do not pin that mean down tightly, and it mixes more slowly than the slopes. On a full Holocentridae run I keep sampling if I want that number larger. The species estimates and the covariate effects in the figures above are the results this demo is built to show, and those draws are stable.

The single-species chains also settled. sp10's single-species R-hat was 1.00, with an effective sample size near 2,000. The chains agreed. What they agreed on was a wide interval centered far from the simulated occupancy. A converged single-species fit can still be the wrong tool for a rare species.

## References

Dorazio, R.M. & Royle, J.A. (2005) Estimating size and composition of biological communities by modeling the occurrence of species. *Journal of the American Statistical Association*, 100, 389–398. <https://doi.org/10.1198/016214505000000015>

Kéry, M. & Royle, J.A. (2016) *Applied Hierarchical Modeling in Ecology: Analysis of Distribution, Abundance and Species Richness in R and BUGS. Volume 1: Prelude and Static Models.* Academic Press.

MacKenzie, D.I., Nichols, J.D., Lachman, G.B., Droege, S., Royle, J.A. & Langtimm, C.A. (2002) Estimating site occupancy rates when detection probabilities are less than one. *Ecology*, 83, 2248–2255. <https://doi.org/10.1890/0012-9658(2002)083[2248:ESORWD]2.0.CO;2>

Zipkin, E.F., DeWan, A. & Royle, J.A. (2009) Impacts of forest fragmentation on species richness: a hierarchical approach to community modelling. *Journal of Applied Ecology*, 46, 815–822. <https://doi.org/10.1111/j.1365-2664.2009.01664.x>

## License

MIT License. Copyright (c) 2026 Bobbie J Suarez. See [LICENSE](LICENSE).
