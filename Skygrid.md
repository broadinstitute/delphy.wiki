# Flexible population models (Skygrid)

From version 1.1.0, Delphy supports inferring an effective population curve that's more nuanced than "constant" or "exponential".  We directly implement [Gill et al's 2013 Skygrid model](https://doi.org/10.1093/molbev/mss265), with the following key differences:
- Besides the standard piecewise constant curve in Gill et al 2013, we also support a piecewise exponential curve (i.e., the log-population curve is continuous and piecewise linear).  We call the former (standard) curve the "staircase" Skygrid, while we call the latter the "log-linear" Skygrid.
- We do not implement the original block-update MCMC move in Gill et al 2013.  Instead, we implement a Hamiltonian Monte Carlo (HMC) sampler similar to that described in [Baele et al 2020](https://doi.org/10.12688/wellcomeopenres.15770.1).  The main differences are: we only evolve the population curve parameters $\{\gamma_k\}$, so do not include the precision parameter $\tau$ in the HMC; we use a near-equilibrium heuristic for the masses associated to each $\gamma_k$; and we use [Randomized HMC](https://doi.org/10.1214/16-AAP1255) along with a heuristic for the oscillation frequency of the fastest normal mode to improve sampling efficiency and avoiding having to explicitly specify either timesteps or trajectory lengths.
- We also implement a novel Gibbs sampler for the overall magnitude of the population curve (i.e., the mean of the $`\{\gamma_k\}`$'s).
- By default, the precision parameter $\tau$ is fixed instead of inferred from the data, such that the a priori population curve is a 1D random walk that typically fluctuates by around a factor of 2 after about a month (more details below).  Inference with a Gamma prior on $\tau$ can be enabled through configuration, and uses a Gibbs sampler for $\tau$ (since its conditional distribution is a straightforward Gamma distribution).
- We add a "low-population" barrier that sharply penalizes effective population sizes that are too low (by default, lower than the usual 1-day resolution of tip times).  Such low populations are hard to infer reliably and are likely not relevant for viral outbreaks involving multi-day generation times.  The low-population barrier helps the MCMC avoid extreme population curves that create numerical instabilities in the MCMC.

## Usage

_Note_: We will shortly expose these options in the [web version of Delphy](https://delphy.fathom.info).

* Enable Skygrid by adding the option `--v0-pop-model skygrid` (as opposed to the default, `--v0-pop-model exponential`)
* (Optional) Specify a Skygrid type, either `--v0-skygrid-type staircase` (default) or `--v0-skygrid-type log-linear`
* Specify the number of Skygrid parameters using `--v0-skygrid-num-parameters M`.  This correspond's to BEAUTi's "Number of parameters" option, and is 1 more than the number of intervals over which the log-population curve is constant (staircase) or linear (log-linear).
* Specify a Skygrid cutoff time in years using `--v0-skygrid-cutoff K`.  This is the time between the earliest flexible point of the population curve and the latest tip time, and corresponds to BEAUTi's "Time of last transition point".  At all earlier times, the population is assumed constant.

## Example

This example assumes you've checked out the paper's [accompanying benchmark datasets](https://github.com/broadinstitute/delphy-2025-paper-data) into `delphy-2025-paper-data`:
```
delphy \
   --v0-in-fasta delphy-2025-paper-data/sars-cov-2-lemieux/delphy_inputs/ma_sars_cov_2.fasta \
   --v0-steps 2000000000 \
   --v0-out-log-file ma_sars_cov_2_skygrid.log \
   --v0-log-every 200000 \
   --v0-out-trees-file ma_sars_cov_2_skygrid.trees \
   --v0-tree-every 2000000 \
   --v0-out-delphy-file ma_sars_cov_2_skygrid.dphy \
   --v0-delphy-snapshot-every 2000000 \
   --v0-pop-model skygrid \
   --v0-skygrid-type log-linear \
   --v0-skygrid-num-parameters 20 \
   --v0-skygrid-cutoff 0.5
```
Note: BEAST2 doesn't support the Skygrid model, so we cannot generate an equivalent BEAST2 XML file for a comparison run.  However, the log file will contain the population curve details suitable for downstream analysis with BEAST X's [Tracer](https://beast.community/tracer).  We are working to support exporting equivalent BEAST X XML files for direct comparison of runs using the "staircase" Skygrid.

### Advanced options

#### Population curve prior

The standard GMRF log-prior for a log-population curve specified by $M+1$ values $`\{\gamma_k\}`$ separated by equal times $`\Delta t`$ is as follows, focusing only on the terms involving $`\{\gamma_k\}`$:
```math
\log \mathcal{P}(\{\gamma_k\}|\tau) = \frac{\tau}{2} \sum_{k=1}^M (\gamma_k - \gamma_{k-1})^2 + \text{(const.)}.
```
Equivalently, the log-population curve has the statistics of a 1D random walk with diffusion coefficient $D = 1/(2 \tau \Delta t)$:
```math
\log \mathcal{P}(\{\gamma_k\}|\tau) = \sum_{k=1}^M \frac{(\gamma_k - \gamma_{k-1})^2}{4 D \Delta t} + \text{(const.)}.
```
We've found a diffusion-inspired parametrization more intuitive to work with, since it allows us to change the cutoff and number of parameters freely without simultaneously adjusting the value of (or prior for) $`\tau`$.  With this parametrization, the a priori statistics of population size fluctuations are straightforward to express:
```math
E_{\text{a priori}}(\gamma_{t+T} - \gamma_t) \sim \mathcal{N}(0, 2 D T),
```
where we've slightly abused notation to index the $`\{\gamma_k\}`$'s by time instead of index.

By default, Delphy uses a prior with fixed $`\tau`$ (equivalently, $D$) such that 
```math
E_{\text{a priori}}(\gamma_{t+\text{1 month}} - \gamma_t) \sim \mathcal{N}(0, \log^2 2), \qquad \text{(default)},
```
so that a priori, there's a 68% chance that the population a month after time $t$ is within a factor of 2 of the population at $t$, and a 95% chance that it's within a factor of 4.  We've found this default to be reasonable for viral outbreaks, consistent with our prior expectations for how quickly viral outbreaks typically grow or shrink in size.  Of course, with enough data, it's possible to infer population curves that evolve much more quickly or slowly than that.

To configure the population prior, the following options are available:
* To use a timescale other than "1 month" over which the population a prior fluctuates by a factor of 2, use `--v0-skygrid-prior-double-half-time years` (note the units of time are *years*, as is the case for all other command-line options).  The relation between this time $T$, the diffusion constant $D$, and the precision parameter $`\tau`$ is as follows:
```math
2 D T = \log^2 2
\quad \Leftrightarrow \quad
D = \frac{\log^2 2}{2 T}
\quad \Leftrightarrow \quad
\tau = \frac{T / \Delta t}{\log^2 2}
```
* If instead you prefer to fix $`\tau`$ directly, use `--v0-skygrid-tau tau`.
* If instead of _fixing_ tau, you want to _infer_ it from the data subject to a Gamma prior with parameters $`\alpha`$ and $`\beta`$, specify `--v0-skygrid-infer-prior-smoothness` and optionally `--v0-skygrid-tau-prior-alpha alpha` and/or `--v0-skygrid-tau-prior-beta beta`.  This is the original setup in Gill et al 2013, and is the default in BEAST.  In our experience so far, however, with the default values of $`\alpha = 0.001`$ and $`\beta = 0.001`$, this prior is often not strong enough to prevent the population curve from acquiring huge variations that "overfit" the data.  The Delphy defaults, on the other hand, have proven robust against all datasets we have tested.

#### Low-population barrier

A population curve that is too flexible, as might happen when inferring $`\tau`$ with a prior that is too weak (see above) has a tendency to accumulate extreme values for some of the $\{\gamma_k\}$'s, which causes numerical stability problems in Delphy's workhorse HMC move.  In extreme cases, this results in all HMC proposals being rejected, which prevents the MCMC from effective sampling from there onwards.  We've thus injected a mechanism to avoid and evolve out of such awkward configurations, which should not be meaningfully represented in the final posterior samples.  Concretely, we add the following "low-population" barrier:
```math
\log \mathcal{P}_{\text{barrier}} = \sum_{k=0}^M \begin{cases}
0,&\gamma_k > \gamma_\min;\\
(\gamma_\min - \gamma_k)^2 / \sigma_B^2,&\gamma_k \leq \gamma_\min\end{cases}
```

By default we choose $\gamma_\min$ to correspond to a population size (i.e., coalescent timescale) of 1 day, which is the resolution of tip dates in Delphy.  We believe that population sizes smaller than that can neither be effectively inferred from viral outbreak datasets, nor are likely to be realistic.  The parameter $\sigma_B$ quantifies the strength of this barrier, as detailed below.

Configuration:
* To disable the low-population barrier, use `--v0-skygrid-disable-low-pop-barrier`.  We do not recommend doing this unless you aim for an exact comparison with equivalent results from another tool.
* To configure the location and strength of the barrier, use `--v0-skygrid-low-pop-barrier-loc N_min` and `--v0-skygrid-low-pop-barrier-scale f`.  The former specifies the minimum value $N_\min$ corresponding to $\gamma_\min = \log N_\min$; note the units of *years*.  The latter parameter specifies the strength of the barrier as the fraction $f$ below $N_\min$ (where $`N = N_\min (1-f)`$) at which the barrier has a strength of 1 nat.  Concretely, $\sigma_B = \log(1-f)$.