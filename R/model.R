#' The tinyAM population and observation model
#'
#' @description
#' tinyAM follows fish as they recruit, survive, and move into older age groups.
#' Catch and survey data help estimate abundance and mortality. Process error
#' describes variation in population dynamics; observation error describes
#' variation in the measurements. This reference specifies the model fitted by
#' [fit_tam()] and simulated by [sim_tam()].
#'
#' Choose a process to describe how departures from the model prediction
#' change over time. With `"iid"`, departures vary independently between years.
#' With `"rw"`, they accumulate over time. With `"ar1"`, they tend to persist
#' from one year to the next but return towards zero. With `"arima"`, you can
#' model effects that persist for several years. For example,
#' `R_settings = list(process = "arima", order = c(2, 0, 0), mu_form = ~ 1)`
#' lets the previous two recruitment deviations help predict the next one.
#'
#' For N, F and M, add the `cor_` prefix to allow correlation between
#' neighbouring ages or age blocks in the same year. For example,
#' `N_settings = list(process = "cor_iid")` allows a good year for survival
#' to affect several ages without carrying the effect into the next year.
#' Use `"off"` to remove the process deviations. Recruitment defaults to
#' a temporal random walk. `R_settings$mu_form` can describe stock-recruit
#' relationships and covariates.
#'
#' `sd_form` in N, F and M settings describes process variation at each age.
#' For example, `~ age_group` estimates shared SDs for groups supplied in
#' `data$catch` for F or `data$pop_covariates` for N/M; it does not pool states.
#' Start with few groups and examine their uncertainty.
#'
#' Supply `data$maturity$spawn_time` to calculate SSB after a fraction of annual
#' mortality, also used by stock-recruit relationships. Omit it for start-of-year
#' SSB. Timing may vary by year and age. Projections use terminal timing at
#' each age unless you supply future values. Weight and maturity do not change seasonally.
#'
#' @details
#' The [model specification diagram](https://paulregular.github.io/tinyAM/analysis/manuscript/tinyam-specification.svg)
#' connects inputs to the settings that use them. The sections below define
#' those relationships and the technical conventions used in fitting and simulation.
#'
#' ## Indices, units, and states
#'
#' Let \eqn{y=y_0,\ldots,Y} denote consecutive historical years and
#' \eqn{a=a_R,\ldots,A} consecutive biological ages. The youngest age,
#' \eqn{a_R}, is the recruitment age and \eqn{A} is the plus group.
#' Projections add years after \eqn{Y}. At least two years and two ages are required.
#' Mathematical subscripts put age before year; R matrices retain years in
#' rows and ages in columns, with columns stacked when vectorized.
#' \eqn{N_{a,y}} is beginning-of-year abundance. Annual instantaneous
#' fishing and natural mortality, \eqn{F_{a,y}} and \eqn{M_{a,y}}, sum to
#' \eqn{Z_{a,y}=F_{a,y}+M_{a,y}}. Stock weight \eqn{W_{a,y}} and mature
#' proportion \eqn{P_{a,y}} are supplied without uncertainty.
#' Optional table `unit` columns label the numerical scale. Catch units also
#' describe N and recruitment; weight is mass per fish. Their product sets
#' biomass and SSB units (thousand fish times kg gives tonnes). F, M and Z
#' are per year. Survey units can differ, and q need not be dimensionless.
#' The model never converts inputs automatically; see [as_tam_data()].
#'
#' Optional catch fleets share N and M but have separate F surfaces:
#' \deqn{F_{a,y}=\sum_f F_{a,y,f},\qquad Z_{a,y}=M_{a,y}+F_{a,y}.}
#' The selected F process operates independently within fleets; sharing SDs or
#' correlations does not correlate their innovations. Typed fleet catch weights
#' determine yield, while stock weights determine biomass and SSB. A stock-wide
#' projection multiplier scales all fleets, preserving their relative F at age.
#'
#' `log_r`, `log_n0`, `log_n`, `log_f`, and `log_m` are absolute latent log
#' states. Full surfaces `log_N`, `log_F`, and `log_M` are constructed from
#' them by recursion, age-block expansion, and projection. An `eta_*` quantity
#' is a deviation from an expected log state, never an additional absolute state.
#' In the equations, \eqn{\mathbf X} contains ordinary predictor values,
#' \eqn{\boldsymbol\beta} contains regression coefficients, \eqn{h} is a
#' structured predictor effect, and \eqn{\eta} is a process deviation.
#' Structured effects can remain active when the residual process is off.
#'
#' ## Recruitment and initial abundance
#'
#' Recruitment is \eqn{R_y=N_{a_R,y}}. The first log recruitment `log_r0` has
#' no process penalty. The default model estimates this level as a fixed effect.
#' Subsequent `log_r` states then follow
#' \deqn{\log R_y=\log R_{y-1}+\epsilon_{R,y},\qquad
#' \epsilon_{R,y}\stackrel{ind}{\sim}N(0,\sigma_R^2),\quad y>y_0.}
#' Alternative [recruitment_formulas] allow deterministic recruitment or IID,
#' AR(1) or ARIMA deviations. The prediction can include covariates and a
#' Beverton-Holt or Ricker curve. For a curve,
#' \deqn{\log R_y=\log g(S_{y-\ell})+
#' \mathbf X_{R,y}^{\mathsf T}\boldsymbol\beta_R+h_{R,y}+\eta_{R,y}.}
#' SSB is mature biomass at the configured spawning time, defined below.
#' Lag defaults to the youngest modeled age. Additional early years without parent SSB
#' use boundary recruitment states without a process penalty. Stock-recruit
#' curves describe medians and require deterministic recruitment or stationary
#' deviations. Stationary processes start at the first eligible year.
#' See [recruitment_formulas] for the equations, units and zero-lag restrictions.
#'
#' Initial older-age abundance is chosen independently of the subsequent N
#' process. For \eqn{a=a_R+1,\ldots,A}, the exponential initializer gives
#' \deqn{N_{a,y_0}=N_{a-1,y_0}\exp(-Z_{a-1,y_0}).}
#' With `"free"`, these log
#' abundances (`log_n0`) are separate unpenalized fixed parameters. With
#' `"latent"`, the same older-age states are integrated without an initial
#' density. Recruitment boundary states, including r0, are fixed by default;
#' `R_settings$init = "latent"` integrates them without an initial density.
#' For `"mono"`,
#' \eqn{\log N_{a,y_0}=\log R_{y_0}-\sum_{j=a_R+1}^a d_j}; for `"capped"`,
#' \eqn{\log N_{a,y_0}=\log R_{y_0}-d_a}, with \eqn{d_j\ge0}.
#' These fixed constraints include the terminal plus group and allow ties.
#' A pooled plus group can exceed a single age's abundance, so imposing these
#' constraints on it is a deliberate biological assumption. Wald intervals
#' at a constraint boundary are only local approximations.
#' The baseline always uses the realized preceding initial-age state.
#' No equilibrium plus-group correction is applied in this first year.
#' This is an initial-state assumption, not a reconstruction of past cohorts.
#'
#' ## Cohort survival
#'
#' For \eqn{y>y_0}, the survivor prediction is
#' \deqn{\widetilde N_{a,y}=N_{a-1,y-1}e^{-Z_{a-1,y-1}},\qquad a_R<a<A.}
#' The plus group also retains its own survivors:
#' \deqn{\widetilde N_{A,y}=N_{A-1,y-1}e^{-Z_{A-1,y-1}}+
#' N_{A,y-1}e^{-Z_{A,y-1}}.}
#' Covariates and process deviations extend that prediction:
#' \deqn{\log N_{a,y}=\log\widetilde N_{a,y}+
#' \mathbf X_{N,a,y}^{\mathsf T}\boldsymbol\beta_N+h_{N,a,y}+\eta_{N,a,y}.}
#' The optional `N_settings$mu_form` supplies ordinary effects and observed-covariate
#' smooths in \eqn{h_N}, evaluated at the destination year and age.
#' This multiplies survivor abundance by its fitted covariate effect after
#' the plus-group survivor sum. It represents apparent gains or losses, not
#' separately identified migration. It does not alter recruitment or N0.
#' Covariates can confound mortality, catchability and survival deviations;
#' source support and sensitivity analysis are needed.
#' With the N process off, \eqn{\eta_{N,a,y}=0}; any supplied covariate effect
#' still modifies survival. Otherwise `log_n` contains the realized log states
#' after the initial year and excludes recruitment. The deviation from the
#' systematic log prediction is \eqn{\eta_N}. Annual lags compare these
#' deviations at the same destination age in different years.
#' See below for the catch-controlled projection coordinates.
#'
#' ## Weight and maturity within a shortened plus group
#'
#' When the oldest biological input age \eqn{A_{\max}} exceeds the modeled
#' plus age \eqn{A}, retain biology for ages \eqn{A,\ldots,A_{\max}}.
#' The last internal age represents \eqn{A_{\max}+}. Internal abundances
#' \eqn{n_{j,y}=N^+_{A+j,y}}, for \eqn{j=0,\ldots,K-1} and
#' \eqn{K=A_{\max}-A+1}, partition \eqn{N_{A,y}} without adding parameters.
#'
#' In the first year, let \eqn{v=\exp(-Z_{A,y_0})}. Geometric survivor shares are
#' \eqn{p_j=(1-v)v^j} for \eqn{j<K-1} and \eqn{p_{K-1}=v^{K-1}} for the
#' hidden plus-group tail. Normalize these shares and set
#' \eqn{n_{j,y_0}=N_{A,y_0}p_j/\sum_k p_k}. This assumes constant plus-group
#' mortality for the initial internal composition, without changing the
#' chosen initial total abundance (`exp`, `free`, `latent`, `mono`, or `capped`).
#'
#' Subsequent predicted components are
#' \deqn{v_{0,y}=N_{A-1,y-1}e^{-Z_{A-1,y-1}},}
#' \deqn{v_{j,y}=n_{j-1,y-1}e^{-Z_{A,y-1}},\quad 1\le j<K-1,}
#' \deqn{v_{K-1,y}=(n_{K-2,y-1}+n_{K-1,y-1})e^{-Z_{A,y-1}}.}
#' Their sum equals the ordinary plus-group cohort prediction. A common
#' scaling factor incorporates the fitted cohort covariate effects and any N process deviation:
#' \deqn{n_{j,y}=N_{A,y}\frac{v_{j,y}}{\sum_k v_{k,y}}.}
#' All hidden ages therefore experience the modeled plus-group mortality,
#' while entrants experience the previous modeled age's mortality.
#' Calculations use log abundances and normalized log shares for stability.
#'
#' Effective terminal biology is
#' \deqn{W_{A,y}^{eff}=\frac{\sum_j n_{j,y}W_{A+j,y}^{input}}{N_{A,y}},\qquad
#' P_{A,y}^{eff}=\frac{\sum_j n_{j,y}W_{A+j,y}^{input}P_{A+j,y}^{input}}
#' {\sum_j n_{j,y}W_{A+j,y}^{input}}.}
#' Weight is abundance-weighted; maturity is biomass-weighted. Thus modeled
#' terminal biomass and mature biomass equal their hidden-age sums exactly,
#' and effective maturity remains a proportion. When all hidden input weights
#' in a year are zero, effective W and P are set to zero (biomass and mature
#' biomass are both zero). Supplied biology at the oldest input age applies
#' to all fish in its hidden plus group.
#'
#' Effective stock weights are used for biomass and SSB; effective catch
#' weights use the same abundance shares for yield (stock fallback if absent).
#' These effective values are used for their respective
#' summaries in both estimation and simulation. Projection biological inputs
#' are averaged over recent years separately at each retained age before this
#' aggregation. Catch/index aggregation, the N/F/M/Z equations, process penalties,
#' and observation equations are unchanged. Formula covariates still use the
#' input rows at modeled ages, not the effective W/P values. If the modeled and biological
#' maximum ages are equal, there is no hidden-age calculation. With hidden
#' ages, `fit$rep$N_plus`, `fit$rep$W`, and `fit$rep$P` report the resulting
#' abundance and effective biology; the inputs remain in `fit$dat`.
#'
#' ## Mortality means and latent states
#'
#' Ordinary and structured predictors define systematic log mortality:
#' \deqn{\log\mu^F_{a,y,f}=\mathbf X_{F,a,y,f}^{\mathsf T}\boldsymbol\beta_F+h_{F,a,y,f},}
#' \deqn{\log\mu^M_{a,y}=\log M^{supplied}_{a,y}+
#' \mathbf X_{M,a,y}^{\mathsf T}\boldsymbol\beta_M+h_{M,a,y}.}
#' Structured effects include the supported Gaussian effects, smooths and
#' density relationships; F also allows relative selectivity curves.
#' An absent F formula contributes zero. Either M contribution may be absent
#' (then contributes zero on the log scale), but at least one is required.
#' The M formula intercept is removed when supplied M is also present.
#' January [density_dependent()] terms enter the mean from the first year
#' unless their input needs that year's mortality to initialize abundance or
#' split the plus group. Such terms enter from year two. The initial mortality
#' determines survival into the second year.
#' F designs use catch covariates; M designs use population covariates.
#' With AR1 M residuals, one age-defined IID random-slope mean term may be
#' added. Its group slopes are drawn once and multiplied by a supplied numeric
#' covariate each year, independently of the AR1 residual matrix. All mean
#' contributions remain constant within M state blocks, which continue to share
#' actual M. Ordinary terms supply any common slope; without them the slopes
#' are centred on zero. See [formula_effects] for cautions about this
#' experimental option.
#'
#' F mean curves with no residual process or with stationary deviations add cumulative non-negative log-F
#' increments for [mono()], or \eqn{\log s(a)} for [logistic()],
#' [normal()] or [double_logistic()]. Parametric curves multiply the
#' ordinary mean F by selectivity, without extra peak normalization. These are fixed curve
#' parameters, separate from Gaussian mean effects and latent F states. Static
#' curves cancel from annual differences, so random walks and integrated
#' ARIMA processes exclude them.
#'
#' Penalized [smooth_formulas] contribute
#' \eqn{h_i^{smooth}=\sum_j\mathbf b_{j,i}^{\mathsf T}\mathbf u_j} to a supported
#' predictor. mgcv supplies the basis and penalty conversion; unpenalized
#' directions join the ordinary predictor.
#' Each penalized block has the proper density
#' \eqn{\mathbf u_j\sim N(0,\sigma_{h,j}^2 I)}, including its normalization. Its SD depends
#' on the retained basis scale and is distinct from F residual-process SD.
#' Factor groups and tensor penalties have separate coefficient blocks.
#' F smooths support deterministic means and stationary deviations,
#' including their age-correlated variants. Check uncertainty when the
#' smooth and the process can explain similar patterns.
#'
#' With `F_settings$process = "off"`, historical \eqn{F=\mu^F}.
#' No F latent states, process SD or correlations are created. Projection
#' controls still scale terminal historical F or solve for total catch.
#' With an active F process, historical F has one `log_f` state per year,
#' fleet and active age block (separate ages when no blocks are supplied):
#' \deqn{\log F_{a,y,f}=\log\mu^F_{a,y,f}+\eta_{F,a,y,f},\qquad y\le Y.}
#' `log_f` is the left-hand side; `eta_log_f` is the deviation on the right.
#' For an active M process, `log_m` has one state per selected year and age
#' block. Its deviation is `eta_log_m = log_m - log_mu_M`, evaluated at the
#' block's first age. The full M surface is the exponential of that state
#' repeated across the block; the mean is not added again. Each mean component
#' must be constant across ages within a fitted block. Blocks share actual
#' states, not just correlated deviations.
#'
#' The M process starts at `M_settings$first_dev_year`, by default the second
#' historical year, and extends through projection years. Before that start,
#' outside selected age blocks, or with M off, \eqn{M=\mu^M}. Default blocks use
#' `cut_ages(ages[-1], unique(range(ages[-1])))`: normally one shared block
#' excluding the youngest age (two older ages form two singletons under the
#' [cut_ages()] endpoint convention). F has no
#' corresponding delayed start or coupled boundary state.
#'
#' `mu_F` and `mu_M` are exponentiated mean *log* surfaces. For zero-mean
#' Gaussian deviations they are medians, not arithmetic means on the natural
#' scale. No lognormal mean correction is applied to these state equations.
#' Observation centering depends on the selected [observation family][observation_families].
#'
#' ## Measured annual covariates
#'
#' Register an uncertain annual predictor in `covariate_settings` to estimate
#' its trajectory with the stock. A measurement \eqn{z_y} with reported
#' standard error \eqn{\sigma_{z,y}} contributes
#' \deqn{z_y\mid x_y\sim N(x_y,\sigma_{z,y}^2).}
#' The underlying annual state \eqn{x_y} follows its own IID, RW or AR1 process.
#' IID and AR1 vary around a series mean; RW starts at an estimated level.
#' AR1 uses a stationary first state and permits signed annual correlation.
#'
#' These quantities are on the process scale. For a log-scale covariate,
#' transform the measurement to its logarithm and approximate its measurement
#' SD by the original SE divided by the original value. The exponentiated
#' state is a conditional median on the original scale. Each measured year
#' enters the likelihood once, even when several formulas use the state.
#' Missing years retain states without measurement contributions. Registered
#' states and their process variation also extend into projections.
#' See [prepare_tam()] for supported scales, formulas and supplied parameters.
#'
#' ## Process distributions
#'
#' The following model applies separately to deviations in recruitment,
#' cohort survival, fishing mortality and natural mortality. Each component
#' has its own parameters. Innovations are independent across components.
#' Omit the age subscript for recruitment.
#' Write \eqn{a} for the position of an age or block among active states.
#' Within a fishery, count steps between ordered states. A block of several
#' ages counts as one state. Fleet processes are independent, even when
#' they share parameters.
#'
#' For IID, random walk and AR(1) processes, each year after the first follows
#' \deqn{\eta_{a,y}=\phi\eta_{a,y-1}+\epsilon_{a,y},\qquad
#' \boldsymbol\epsilon_y\sim\mathcal{N}(\mathbf{0},\boldsymbol\Sigma).}
#' The autoregressive coefficient \eqn{\phi} determines how much of the
#' previous year's deviation persists.
#' Innovations are independent across years. In all processes, the SD
#' \eqn{\sigma_{\eta,a}} measures the size of new annual shocks at one age.
#'
#' Recruitment, cohort survival and mortality innovations have mean zero
#' on the log scale. Given the previous states and current predictors,
#' setting the innovation to zero gives the conditional median of the
#' individual transition on the original scale.
#'
#' For independent ages, \eqn{\boldsymbol\Sigma} is diagonal with entries
#' \eqn{\sigma_{\eta,a}^2}. With the `cor_` prefix,
#' \deqn{\Sigma_{a,a'}=\sigma_{\eta,a}\sigma_{\eta,a'}\rho^{|a-a'|},}
#' where \eqn{\rho} is the correlation between innovations in adjacent states.
#'
#' * **Independent years** (`"iid"`, `"cor_iid"`). With \eqn{\phi=0}, all deviations,
#'   including those in the first year, follow the innovation distribution.
#' * **Random walk** (`"rw"`, `"cor_rw"`). With \eqn{\phi=1}, the innovations are
#'   annual increments. The first process year \eqn{y_*} has no increment
#'   penalty. Conditional on the starting state, the covariance is
#'   \eqn{\operatorname{Cov}(\eta_{a,y},\eta_{a',y'})=
#'   \Sigma_{a,a'}\min(y-y_*,y'-y_*)}. The increment likelihood leaves
#'   the initial level unconstrained.
#' * **Stationary AR(1)** (`"ar1"`, `"cor_ar1"`). The model estimates
#'   \eqn{\phi} with \eqn{0\leq\phi<1}. At a given age, \eqn{\phi} equals the
#'   correlation between deviations in consecutive years. The first deviations have a
#'   multivariate Normal distribution with zero mean and covariance
#'   \eqn{\boldsymbol\Sigma/(1-\phi^2)}. For any pair of years,
#'   \deqn{\operatorname{Cov}(\eta_{a,y},\eta_{a',y'})=
#'   \frac{\Sigma_{a,a'}}{1-\phi^2}\phi^{|y-y'|}.}
#'   The marginal SD at age \eqn{a} is
#'   \eqn{\sigma_{\eta,a}/\sqrt{1-\phi^2}}. It depends on annual persistence
#'   and does not depend on age correlation.
#'
#' ### ARIMA processes
#'
#' For `"arima"` and `"cor_arima"`, supply `order = c(p, d, q)` as in
#' [stats::arima()]. The autoregressive order \eqn{p} counts past values.
#' The moving-average order \eqn{q} counts past innovations. Set \eqn{d=0}
#' to model deviations directly, or \eqn{d=1} to model their annual changes.
#' \deqn{w_{a,y}=\eta_{a,y}-d\,\eta_{a,y-1}.}
#' \deqn{w_{a,y}=\sum_{i=1}^p\phi_i w_{a,y-i}
#' +\epsilon_{a,y}+\sum_{j=1}^q\theta_j\epsilon_{a,y-j}.}
#' The coefficients \eqn{\phi_i} and \eqn{\theta_j} can have either sign.
#' The model constrains the autoregressive part to be stationary and the
#' moving-average part to be invertible. The process for \eqn{w} starts
#' in its stationary distribution. When \eqn{d=1}, the starting level has
#' no process penalty and mean terms enter through annual changes. The
#' model adds no automatic drift.
#'
#' The order applies across years. Within a year, `"cor_arima"` uses the same
#' age covariance \eqn{\boldsymbol\Sigma} as above. The temporal coefficients
#' are common to all active ages or blocks within a component or fleet.
#' Use `F_settings$cor_form` to share coefficients between fleets.
#' Orders `c(0, 0, 0)`, `c(0, 1, 0)` and `c(1, 0, 0)` give IID, random walk and
#' AR(1) processes at matching parameter values. Short histories can give
#' imprecise estimates, especially if AR and MA effects nearly cancel.
#'
#' ### Process scales and correlations
#'
#' Scalar SDs use `exp(log_sd_*)`.
#' Ordinary age-based `sd_form` formulas replace scalar SDs with
#' \eqn{\log\sigma_{\eta,a}=\mathbf X_{\sigma_\eta,a}^{\mathsf T}
#' \boldsymbol\beta_{\sigma_\eta}}. Sharing an SD does not share states.
#' Designs must be finite, identifiable and constant across years at each
#' active age. Formulas can include numeric and categorical terms but exclude
#' temporal variation and structured random effects. N process SDs apply to
#' destination ages above the recruitment age. `R_settings` controls recruitment
#' SD separately. Initial abundance has no separate SD parameter.
#' M SD designs must be constant within each fitted state block.
#'
#' Default `~ 1` retains scalar `log_sd_*` parameters. Other formulas estimate
#' `sd_beta_*` coefficients on the log-SD predictor scale: these may be negative
#' and are not individually SDs. `fit$pop$sd_F`, `sd_N` and `sd_M` contain
#' derived positive SD profiles and RTMB confidence intervals for nondefault
#' formulas. Reported M ages identify state-block starts. Numerical convergence
#' does not establish support for every SD group; inspect [check_tam()],
#' uncertainty and simpler sharing structures, especially when estimating M.
#'
#' For N, F and M, fitted annual AR(1) correlations and the age correlations
#' in `"cor_iid"` and `"cor_ar1"` use the inverse logit and lie between zero
#' and one. The age correlation in `"cor_rw"` and `"cor_arima"` uses `tanh()` and can be negative
#' (\eqn{-1<\rho<1}). Estimating age correlation requires at least two
#' active states. A fleet with only one block has no age correlation.
#' Recruitment and measured covariates use one-dimensional processes.
#' See the sections above and [recruitment_formulas] for their initial states.
#'
#' An independent random walk has no correlation parameters. With only one row
#' of states, the SD stays fixed because there are no increments. The effect
#' of a mean term on RW increments depends on its year-to-year changes.
#' The same rules apply to ARIMA processes with \eqn{d=1}.
#' [prepare_tam()] rejects N mean designs with linearly dependent changes.
#' For F, it first drops time-invariant columns with a
#' warning, then rejects any remaining dependence among changes. For M,
#' [fit_tam()] fixes a mean coefficient at its starting value if it cancels
#' from every increment and affects no cells outside the M process.
#'
#' ## Catchability and observations
#'
#' For survey observation row \eqn{i},
#' \deqn{\log q_{a,y,j}=\mathbf X_{q,a,y,j}^{\mathsf T}\boldsymbol\beta_q+h_{q,a,y,j}}
#' under the default `q_link = "log"`. Here \eqn{j} identifies the survey.
#' For an observation row \eqn{i}, write the selected-link predictor as
#' \eqn{\ell_{q,i}=\mathbf X_{q,i}^{\mathsf T}\boldsymbol\beta_q+h^{add}_{q,i}}.
#' The additive part includes supported steps, smooths and Gaussian effects.
#' Write \eqn{s_i} for a parametric selectivity curve, or one if absent.
#' The log link gives \eqn{q_i=\exp(\ell_{q,i})s_i}, absorbing \eqn{\log s_i}
#' into \eqn{h_q} in the first equation.
#' The optional `q_link = "logit"` gives
#' \eqn{q_i=s_i/(1+\exp(-\ell_{q,i}))}.
#' Supported curves are at most one, so full q also lies between zero and one.
#' This bounds the full prediction, including covariates; it is not a prior.
#' Formula coefficients are `log_q` or `logit_q`, respectively.
#' Ordinary terms in `q_form` build \eqn{X_q}. An additive [mono()] term
#' builds cumulative step indicators; its optimized increments are
#' `dq`, on the selected link scale. For level \eqn{k}, its contribution is
#' \eqn{\sum_{j<k}d_j}. A zero step gives an exact plateau. Separate `by`
#' groups have independent steps; ordinary terms supply their baselines.
#' Monotonicity holds with other covariates held constant.
#' Gaussian contributions to \eqn{h_q} can be IID, random intercepts, anchored RWs,
#' or stationary AR1 processes; see [formula_effects]. Their normalized densities
#' include each unique state or increment once, rather than each observation row.
#' A categorical `by` separates trajectories with shared process parameters;
#' numeric `by` multiplies one shared trajectory. Logistic terms multiply the
#' inverse-link prediction by rising selectivity curves, so the logit link still
#' restricts the full catchability to below one.
#'
#' Catch and index predictions are
#' \deqn{\widetilde C_{a,y,f}=N_{a,y}\frac{F_{a,y,f}}{Z_{a,y}}
#' (1-e^{-Z_{a,y}}),\qquad
#' \widetilde I_{a,y,j}=q_{a,y,j}N_{a,y}e^{-\tau_{a,y,j} Z_{a,y}},}
#' where \eqn{\tau_{a,y,j}\in[0,1]} is survey sampling time. Fleet catch uses
#' total Z, including all fleets. Omit \eqn{f} and use total F for aggregated catch.
#' With [q_power()] in `q_form`, write the abundance at sampling time as
#' \eqn{D_i=N_{a_i,y_i}e^{-\tau_iZ_{a_i,y_i}}}.
#' The log link then gives
#' \deqn{q_i=q_{0,i}D_i^{p_i-1},\qquad \widetilde I_i=q_{0,i}D_i^{p_i},
#' \qquad p_i=\exp(\gamma_i)>0.}
#' Ordinary and other q terms determine \eqn{q_0}. Abundance is not centered;
#' this retains the usual SAM power relationship and its baseline-q sharing.
#' Missing power-group labels fix p to one while retaining the observation.
#' For each positive observation \eqn{Y_i} under the default [lognormal()],
#' conditional on states,
#' \deqn{\log Y_i\sim N(\log\widetilde Y_i,\sigma_{Y,i}^2),\qquad
#' \log\sigma_{Y,i}=\log\sigma_{Y,i}^{supplied}+
#' \mathbf X_{\sigma_Y,i}^{\mathsf T}\boldsymbol\beta_{\sigma_Y}+h_{\sigma_Y,i}.}
#' Catch and survey SDs have separate designs and coefficients. Gaussian formula
#' effects and penalized smooths contribute to \eqn{h_{\sigma_Y,i}} on the log-SD scale.
#' See [formula_effects] and [smooth_formulas]. Without a supplied
#' SD the baseline is one; with a supplied SD the formula intercept is removed.
#' All supplied SDs and M offsets must be positive and finite; formula covariates
#' must produce one finite design row per observation.
#' Predictions \eqn{\widetilde Y} are conditional medians. Arithmetic means
#' are \eqn{\widetilde Y_i\exp(\sigma_{Y,i}^2/2)}.
#' Observation errors are independent by default. With `cor_str = "ar1"`,
#' a survey or catch fleet has within-year log-error covariance
#' \deqn{\operatorname{Cov}(\log Y_i,\log Y_{i'})=
#' \sigma_{Y,i}\sigma_{Y,i'}\rho_j^{|a_i-a_{i'}|},
#' \qquad 0 < \rho_j < 1.}
#' This uses the same marginal SDs and medians. Each enabled series estimates
#' one adjacent-age correlation shared across years. For a gap of two ages,
#' the correlation is \eqn{\rho^2}. Years and series remain conditionally independent.
#' Check that the data support separate estimation of observation and population
#' process correlations when both are enabled.
#' This correlation option applies only to ordinary lognormal observations.
#' For other families, `sd_form` controls the family's positive dispersion:
#' log-SD, Gamma CV, generalized-gamma Prentice scale, or square root of Tweedie
#' dispersion. Generalized gamma requires one constant scale per series.
#'
#' With an experimental delta family, the population prediction
#' \eqn{\widetilde{Y}_i} is the conditional arithmetic mean across zeros and
#' positives. Each fleet or survey \eqn{j} has a soft detection scale
#' \eqn{\widetilde{Y}_{50,j}} (the predicted catch or index at which half of
#' observations are expected to be zero). With
#' \eqn{r_i=\widetilde{Y}_i/\widetilde{Y}_{50,j}}, the probability of recording a
#' positive is \eqn{r_i/(1+r_i)} for logit-link delta and
#' \eqn{1-\exp[-\log(2)r_i]} for Poisson-link delta. The conditional positive mean is
#' \eqn{\widetilde{Y}_i/\Pr(Y_i>0)}.
#' The positive component can be lognormal, Gamma, or generalized gamma.
#' Gamma and generalized gamma also support positive-only fits with predictions
#' on the arithmetic mean scale. Tweedie observations have arithmetic mean
#' \eqn{\widetilde{Y}_i}, variance \eqn{\phi_i\widetilde{Y}_i^{\xi_j}}, and
#' probability of zero \eqn{\exp[-\widetilde{Y}_i^{2-\xi_j}/(\phi_i(2-\xi_j))]}.
#' All families other than ordinary lognormal use independent observation
#' errors conditional on the modeled states.
#' See [observation families][observation_families] for the encounter link,
#' positive densities and likelihood contributions.
#'
#' NA records are missing under all families. Positive-only families also
#' exclude sampled zeros. Population states and predictions are calculated
#' throughout the model grid. Complete catch, weight, and maturity year-age grids are required;
#' surveys may be sparse. Reducing the maximum age sums catch and index within
#' year and fleet or survey. Weight and maturity use the hidden-age
#' abundance and biomass weighting described above. Other covariates come from the plus age
#' or the first available older age. Native delta and Tweedie observations are pooled only
#' across complete sampled age groups. See [observation families][observation_families]
#' for details on input resolution and missing terminal observations.
#'
#' ## Likelihood and inference
#'
#' The joint negative log-likelihood sums the negative log densities for
#' recruitment, active population processes, Gaussian formula effects,
#' penalized smooths, catch/index observations, and registered covariate
#' processes and measurements. Each annual covariate measurement contributes
#' once. Unpenalized initial states have no initial density. Gaussian
#' normalizing constants are retained; there are no added hyperparameter priors.
#' Positive catch/index densities use the log-observation scale. For a density
#' defined on the response scale, this includes the \eqn{+\log Y_i} term in
#' its log density on the log scale. Sampled zeros instead contribute their
#' probability mass under delta or Tweedie families. Missing records contribute
#' nothing. The response-scale Jacobian \eqn{-\sum_{i:Y_i>0}\log Y_i} is
#' omitted because it is constant for the same positive observations. Comparisons
#' still need matching observations and likelihood measures; see [information_criteria].
#' Population states use log coordinates. Subtracting the conditional prediction
#' from each log state gives a triangular transformation with unit diagonal.
#' The ARIMA likelihood uses the prediction error variance for each year.
#' This accounts for uncertainty about innovations before the time series began.
#'
#' [fit_tam()] integrates active population states, Gaussian formula effects,
#' penalized smooth coefficients and registered covariate states using RTMB's
#' Laplace approximation. Population blocks include active `log_r`, `log_n`,
#' `log_f` and `log_m`, plus `log_n0` for `init = "latent"`. When the N process
#' is active, catch-controlled projections use `eta_n_proj` for future cohort
#' innovations.
#' `R_settings$init = "latent"` also integrates `log_r0` and any `log_r_init`
#' boundary states. Their EDF is counted with other initial effects, separately
#' from subsequent recruitment innovations. Powers remain fixed effects.
#' Other estimated parameters are fixed effects optimized by `nlminb`:
#' regression and curve coefficients, observation and process scales,
#' correlations, AR and MA coefficients, detection scales, distribution shapes and free `log_n0`.
#' The `dq` increments have a zero lower bound. Uncertainty is a
#' local Gaussian approximation from curvature, with delta-method uncertainty
#' for reported quantities. Boundary steps can have unreliable symmetric Wald
#' intervals. Convergence checks assess gradients (accounting for active step
#' bounds) and positive-definite curvature, not biological identifiability.
#' Inspect optimizer status as well. Unpenalized latent starting levels in
#' random walks or integrated ARIMA processes require care when comparing
#' likelihoods with models having proper initial distributions.
#'
#' ## Projection and simulation
#'
#' Each fleet keeps its age pattern of fishing mortality from the final
#' historical year \eqn{Y}. In year \eqn{y=Y+h}, the multiplier \eqn{k_{h,f}}
#' applies to fleet \eqn{f} at every age. It always scales the rate in year
#' \eqn{Y}, even if fishing stopped in the previous projection year.
#' \deqn{F_{a,y,f}=k_{h,f}F_{a,Y,f},\qquad
#' Z_{a,y}=M_{a,y}+\sum_f F_{a,y,f}.}
#' Different multipliers can change the age pattern of total F. Projections
#' have no new F process states. Recruitment, N and active M processes continue
#' under the fitted equations. ARIMA projections use the fitted history,
#' including information about past innovations. Uncertainty in those
#' innovations affects the forecast when moving-average terms are present.
#'
#' Supply multipliers directly with `proj_settings$F_mult` or specify catch
#' biomass targets with `proj_settings$catch`. A number or annual vector sets
#' one multiplier for all fleets or one total catch target per year. A named
#' list or matrix sets separate controls for each fleet. See [prepare_tam()].
#'
#' For fleet targets the model solves for all nonnegative multipliers together
#' each year. The same total mortality enters the catch equation for every
#' fleet. The target uses predicted catch numbers and fleet catch weights.
#' \deqn{C^{mass}_{y,f}=\sum_a W^{catch}_{a,y,f} N_{a,y}
#' \frac{F_{a,y,f}}{Z_{a,y}}(1-e^{-Z_{a,y}}).}
#' For a total target, the model solves for one common multiplier \eqn{k_h}
#' such that \eqn{\sum_f C^{mass}_{y,f}=C^{mass}_y}. Catch targets constrain
#' modeled removals in abundance-times-weight units. Simulated observations can
#' differ from those targets. The model updates plus-group biology before
#' solving each year and reports an error for unattainable targets.
#'
#' A zero fleet multiplier or fleet catch target closes that fleet for the year.
#' A zero total catch target closes all fleets. Fixed zero F has zero uncertainty
#' on its reported scale. A shared F multiplier of zero gives a warning and
#' uses `1e-12`. Catch control with zero-lag recruitment and spawning-time SSB
#' is rejected because F and recruitment depend on each other.
#'
#' When the N process is active, catch-controlled projections use `eta_n_proj`
#' for new log-scale cohort innovations. The selected process
#' converts each innovation into a cohort deviation. The model adds the deviation
#' to predicted log abundance before solving that year's fishing mortality.
#' The process SD and any correlations carry into the forecast. [tidy_par()]
#' reports the resulting absolute abundance and its uncertainty.
#'
#' Active M processes continue into projection years. For AR(1), the
#' conditional log-scale forecast at age \eqn{a} in block \eqn{b(a)} is
#' \eqn{\log\mu^M_{a,Y+h}+\phi^h\eta_{M,b(a),Y}}. Random walks carry forward
#' the terminal deviation. Independent years return to the log mean.
#' Simulations use the same annual innovation covariance as the fitted model.
#'
#' By default, weight and maturity use age-specific arithmetic means over
#' the requested recent historical years. Other fixed inputs use the last
#' available table year. Rows marked `is_proj = TRUE` in [make_tam_data()]
#' replace individual defaults. The model evaluates the fitted relationships
#' at these values. Projection intervals condition on the supplied assumptions.
#' Latent covariates follow their fitted processes. Changes to predictors of
#' historical F do not alter projected selectivity.
#' Numeric recruitment-year trends
#' continue at the projected year, and eligible annual-factor recruitment reuses
#' its terminal coefficient. Future catch and index observations are
#' missing. New formula levels cannot be estimated solely from unobserved future
#' data. See [recruitment_formulas] and [smooth_formulas] for terms whose
#' fitted contribution is held at the terminal historical year.
#'
#' [nll_fun()] simulation first draws mortality and then advances abundance
#' chronologically. Recruitment uses parent SSB from that same realization,
#' including updated biology within a shortened plus group. Predictions and
#' observation draws then use each row's SD. For random walks and integrated
#' ARIMA processes, F and M start from the supplied first latent row.
#' The N process retains its first `log_n` row and computes that row's residual
#' against the newly generated cohort prediction. Initial older-age abundance,
#' first recruitment and additional early recruitment boundaries retain their
#' supplied values, including when integrated with `init = "latent"`.
#'
#' [sim_tam()] can hold parameters fixed, draw fixed effects with their estimated
#' covariance while retaining fitted random states, or draw all parameters with
#' the approximate joint precision. These are local Gaussian uncertainty draws,
#' not an exact posterior sampler. Negative drawn `dq` values are clipped to
#' zero. `redraw_random = TRUE` then regenerates process histories across the
#' whole modeled period; it is not a future-only forecast conditional on all
#' historical states. With `FALSE`, observations alone are redrawn conditional
#' on the fitted or sampled states. Missing observation cells remain `NA` in
#' simulations and are excluded from observed catch and yield totals.
#'
#' ## Derived quantities and uncertainty tables
#'
#' Annual abundance, biomass and spawning biomass are
#' \deqn{N_y=\sum_a N_{a,y},\qquad B_{a,y}=N_{a,y}W_{a,y},\qquad
#' B_y=\sum_a B_{a,y},}
#' \deqn{S_{a,y}=B_{a,y}P_{a,y}e^{-\tau_{a,y}Z_{a,y}},\qquad
#' S_y=\sum_a S_{a,y}.}
#' Here \eqn{\tau_{a,y}} is `data$maturity$spawn_time`, zero if absent. Each supplied
#' fraction applies to both F and M and may vary by year and age. The timing
#' column must contain finite values in `[0, 1]` at every supplied biological
#' age. Hidden ages contribute with their own timing before aggregation;
#' spawning times are not averaged. With age-specific timing, SSB sums
#' contributions at different spawning dates rather than one common date.
#' Mortality is constant within each year. This same
#' quantity supplies parent
#' SSB for recruitment. Weight and maturity retain their supplied definitions;
#' seasonal growth, maturation and an additional sex-ratio adjustment are not
#' introduced. Fully selected F
#' is \eqn{\max_a F_{a,y}} and selectivity is F divided by that maximum.
#' `F_bar` and `M_bar` are abundance-weighted means over their selected ages.
#' Model matrices `N`, `B` and `S` store the age contributions; `N_total`,
#' `B_total` and `S_total` store these annual sums. Tidy annual tables use
#' `abundance`, `biomass` and `ssb`, and `recruitment` stores \eqn{R_y}.
#'
#' F age blocks share actual mortality, not just mean selectivity or process
#' deviations. With `F_settings$age_breaks`, each active year--block has one
#' absolute log-F state; its realized F is repeated across member ages. Ages
#' below the first boundary have exactly zero F. Explicit boundaries are
#' left-closed and right-open and must end at the oldest modeled age plus one.
#' Process densities and age correlations apply to unique ordered
#' blocks. Initial states, SD interpretations and correlation transformations
#' otherwise retain their existing conventions. Zero-F ages create no latent F
#' states or catch residuals; their catch predictions are exactly zero. Survey
#' observations at these ages remain in the index likelihood.
#' Projections scale only the fished part of terminal F. Catch-target feasibility
#' uses biomass at ages with positive terminal F.
#' Total catch sums numbers; yield uses catch weights, falling back to stock
#' weights when no catch weights are supplied. Observed totals omit missing cells; predicted
#' totals sum the catch predictions over all cells. The predictions are medians
#' for ordinary lognormal catch and arithmetic means for other catch families.
#'
#' Optional `weight$type` distinguishes complete stock and catch weights
#' on the same biological year-age grid. Untyped or stock-only inputs
#' use stock weights for both purposes. In the equations above, W denotes stock
#' weight. Yield is catch biomass,
#' \eqn{C^{mass}_y=\sum_{a,f} C_{a,y,f}W^{catch}_{a,y,f}}; catch targets use
#' these same catch weights. Effective plus-group catch weights use the same
#' abundance shares as stock weights, retaining all biological ages. Projection
#' averages are calculated separately by age, type and fleet over training years.
#' Stock weights have no fleet label. Catch weights can be one shared complete
#' grid or complete grids for every catch fleet, never partial fleet overrides.
#' Stock and catch weights share one optional mass-unit label, conventionally kg.
#' They describe values without converting them. This adds no parameters and
#' does not change the catch-number likelihood. `fit$rep$W` remains stock
#' weight; `fit$rep$W_catch` reports effective catch weights.
#'
#' Annual surplus production (`production`) is the change in total stock
#' biomass from the start of one year to the start of the next, plus the
#' predicted catch biomass across all fleets during that year. It equals
#' \eqn{B_{y+1} - B_y + C^{mass}_y}. The annual rate (`production_rate`)
#' divides this quantity by \eqn{B_y} and is a fraction per year. Both can
#' be negative. The rate is undefined (`NA`) when starting biomass is zero.
#' The final modeled year has no following biomass estimate,
#' so both series end one year earlier.
#'
#' Tidied estimates and confidence limits are on reported scales. `se` stays on
#' the estimation scale, identified by `se_scale`. For log quantities, limits are
#' \eqn{\exp(\widehat\ell\pm z\,SE_\ell)}. A small log-scale SE approximates
#' relative uncertainty (CV), but it is not universally a CV. Use the asymmetric
#' confidence interval when uncertainty is large. Zero derived totals cannot
#' have finite log-scale intervals. See [tidy_par()] and [tidy_sdrep()].
#'
#' @examples
#' data <- cod_obs
#' data$maturity$spawn_time <- 0.25
#' data$catch$age_group <- factor(
#'   ifelse(data$catch$age < 6, "young", "older")
#' )
#' dat <- prepare_tam(data,
#'   F_settings = list(process = "cor_rw", sd_form = ~age_group),
#'   N_settings = list(process = "iid", sd_form = ~1)
#' )
#' make_par(dat)$sd_beta_f
#'
#' @seealso [prepare_tam()], [make_par()], [nll_fun()], [fit_tam()], [sim_tam()],
#'   [dprocess()], [rprocess()], [mono()]
#' @name tinyAM-model
NULL
