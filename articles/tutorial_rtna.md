# Regression Transition Network Analysis (RTNA) with the Nestimate R package

## Introduction

Transition network analysis (TNA) estimates how likely each state is to
follow another (Saqr et al., 2025; Tikka, López-Pernas, & Saqr, 2025).
It gives one network for all the data. Regression transition network
analysis (RTNA) goes one step further and asks what these probabilities
depend on. For example, do skilled students move from coding to testing
more often than less skilled students? Does this change over the weeks
of a course?

RTNA answers with regression. Each state has its own multinomial logit
model (Agresti, 2002), which predicts the next state from the
covariates. The probability of moving from state $`i`$ to state $`j`$ at
covariate values $`z`$ is

``` math
p_{ij}(z) = \frac{\exp(\alpha_{ij} + \beta_{ij}^\top z)}{\sum_k \exp(\alpha_{ik} + \beta_{ik}^\top z)}.
```

Here $`\alpha_{ij}`$ is the intercept and $`\beta_{ij}`$ holds the
covariate effects. One next state serves as the reference, with its
coefficients set to zero. A model without covariates gives the ordinary
TNA network.

The Nestimate package (Saqr, López-Pernas, & Misiejuk, 2026) has a
function for each step of the analysis.

| Question | Function |
|----|----|
| How do the transitions depend on covariates? | [`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md) |
| What is the network at a given covariate value? | [`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md) |
| Which transitions differ between two values, and by how much? | [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md) |
| How does a transition change along a covariate? | [`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md) |
| Do the covariates improve the prediction of the next state? | [`transition_cv()`](https://pak.dynasite.org/Nestimate/reference/transition_cv.md) |
| Do the effects hold with random intercepts for students? | `transition_regression(mixed = TRUE)`, [`effects_agreement()`](https://pak.dynasite.org/Nestimate/reference/effects_agreement.md) |
| Does the model reproduce the data? | [`simulate()`](https://rdrr.io/r/stats/simulate.html) |

The tutorial uses simulated data, so the true effects are known. The
last section compares them with the estimates.

## Data

The data describe 120 simulated students learning to program. Each
student has six weekly sessions. In a session, the student moves between
five activities: `Plan`, `Read`, `Code`, `Test` and `Debug`.

There are two tables. `sessions` has one row per activity. `students`
has one row per student, with a `skill` score from 0 to 1.

``` r

library(Nestimate)
library(cograph)
set.seed(2026)
```

``` r

sessions <- read.csv("https://pak.dynasite.org/Nestimate/data/rtna-sessions.csv")
students <- read.csv("https://pak.dynasite.org/Nestimate/data/rtna-students.csv")
```

``` r

head(sessions)
```

      student session week step activity
    1    S001 S001-w1    1    1     Plan
    2    S001 S001-w1    1    2     Test
    3    S001 S001-w1    1    3     Code
    4    S001 S001-w1    1    4     Test
    5    S001 S001-w1    1    5     Code
    6    S001 S001-w1    1    6    Debug

``` r

head(students)
```

      student skill
    1    S001 0.699
    2    S002 0.557
    3    S003 0.140
    4    S004 0.286
    5    S005 0.555
    6    S006 0.025

Three covariates influence what a student does next: the student’s
skill, the week (1 to 6) and the position in the session. The simulation
includes nine effects of these covariates. The table `truth` lists them.
The column `true_difference` shows how much the probability of a
transition changes when the covariate goes from its lower to its upper
quartile.

``` r

truth <- read.csv("https://pak.dynasite.org/Nestimate/data/rtna-truth.csv")
```

``` r

subset(truth, built_in)
```

           term  from    to true_reference true_comparison true_difference built_in
    11    skill  Read  Code      0.6414208      0.72920625      0.08778544     TRUE
    13    skill  Code  Test      0.6471683      0.80574807      0.15857975     TRUE
    17    skill  Code Debug      0.2208294      0.10435089     -0.11647847     TRUE
    20    skill  Test Debug      0.3291044      0.23323322     -0.09587116     TRUE
    27     week  Plan  Read      0.2364348      0.09125123     -0.14518356     TRUE
    30     week  Plan  Code      0.6426964      0.82354359      0.18084719     TRUE
    34     week Debug  Test      0.4316234      0.61651190      0.18488855     TRUE
    44 progress  Test  Plan      0.1129486      0.07181217     -0.04113644     TRUE
    53 progress  Code  Test      0.6811807      0.77239649      0.09121576     TRUE

## The transition network

The first step is an ordinary transition network. Each session is one
sequence, and `step` gives the order of the activities.

``` r

net <- build_tna(sessions, action = "activity", actor = "session", order = "step")
net
```

    Transition Network (relative probabilities) [directed]
      Weights: [0.041, 0.731]  |  mean: 0.250

      Strongest edges (10 of 20):
       from  to    weight
       Plan  Code  0.731
       Code  Test  0.718
       Read  Code  0.679
       Debug Test  0.525
       Test  Code  0.512
       Debug Code  0.327
       Test  Debug 0.284
       Read  Plan  0.177
       Code  Debug 0.166
       Plan  Read  0.162

      extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
      extract_initial_probs() the initial probabilities.

The strongest transitions are from `Plan` to `Code` (0.73), from `Code`
to `Test` (0.72) and from `Read` to `Code` (0.68). This network combines
all students and all weeks. It cannot show whether skilled students
behave differently, or whether behaviour changes over time.

``` r

plot(net)
```

![](tutorial_rtna_files/figure-html/network-plot-1.png)

Pooled transition network estimated from all sessions of all students.

## Fitting the regression

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
fits the model. It needs the network, the covariates and the unit of
resampling:

- `week` is already in the event data.
- `skill` is in the `students` table, which is joined by `student`.
- `progress` is the position in the session, from 0 (start) to 1 (end).
  The function computes it.
- `actor` is the unit that the bootstrap resamples. Each student has six
  sessions, and these resemble each other, so whole students are
  resampled. If students worked in groups, whole groups would be
  resampled.

``` r

fit <- transition_regression(net, covariates = c("skill", "week", "progress"), actor = "student",
                             covariate_data = students, by = "student")
fit
```

    Transition regression: 15889 transitions from 5 states
      Covariates: skill, week, progress
      Resampling unit: student
      Rows fitted: 5 multinom
      Converged: 5 of 5 rows
      summary() gives the fit of every row; transition_effects() and predicted_network() read the model.

``` r

summary(fit)
```

       from transitions targets parameters  deviance estimator converged
    1  Code        5333       4         12  8824.706  multinom      TRUE
    2 Debug        2362       4         12  4978.888  multinom      TRUE
    3  Plan        1489       4         12  2392.012  multinom      TRUE
    4  Read        1671       4         12  3126.051  multinom      TRUE
    5  Test        5034       4         12 11526.749  multinom      TRUE

The data contain 15,889 transitions. The table has one row per activity,
and all five models converged.

## Predicted networks

Regression coefficients are hard to read here, because each one compares
two possible next activities. It is easier to look at the predicted
networks. The plot shows the network of a less skilled student (lower
quartile) beside that of a more skilled student (upper quartile).

``` r

plot(fit, term = "skill", threshold = 0.05, edge_label_size = 1.4)
```

![](tutorial_rtna_files/figure-html/predicted-skill-1.png)

Predicted transition networks at the lower and upper quartiles of skill;
edges below 0.05 are not drawn.

[`predicted_network()`](https://pak.dynasite.org/Nestimate/reference/predicted_network.md)
gives the network at any chosen value. At a skill of 0.9, `Code` leads
to `Test` with a probability of 0.85. In the network of all students, it
was 0.72.

``` r

skilled <- predicted_network(fit, term = "skill", value = 0.9)
skilled
```

    Transition Network (relative probabilities) [directed]
      Weights: [0.029, 0.848]  |  mean: 0.250

      Strongest edges (10 of 20):
       from  to    weight
       Code  Test  0.848
       Read  Code  0.752
       Plan  Code  0.716
       Test  Code  0.594
       Debug Test  0.532
       Debug Code  0.302
       Test  Debug 0.184
       Plan  Read  0.175
       Read  Plan  0.144
       Test  Read  0.127

      extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.

## Covariate effects

[`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
measures how much each transition changes when a covariate goes from its
lower to its upper quartile. This change is called the average marginal
effect (AME). An AME of 0.10 means that the transition becomes 10
percentage points more likely.

Each AME has a 95% confidence interval from a bootstrap of 1,000
resamples of the students (Davison & Hinkley, 1997). With
`adjust = TRUE`, the p-values are also adjusted for testing many
transitions (Storey, 2002).

``` r

set.seed(2026)
eff <- transition_effects(fit, iter = 1000, cores = 8, adjust = TRUE)
```

``` r

print(summary(eff))
```

    Transition effects of skill: p75 (0.718) against p25 (0.205)
      17 transitions tested; 7 intervals exclude zero (3 rise, 4 fall); 10 below adjusted p 0.05
      [95% interval]

     from    to  p25  p75           difference             ratio     p p_adjusted
     Code  Test 0.62 0.81    0.18 [0.15, 0.21] 1.29 [1.24, 1.35] 0.002     0.0016
     Code Debug 0.24 0.09 -0.15 [-0.18, -0.12] 0.39 [0.32, 0.47] 0.002     0.0016
     Test Debug 0.36 0.22 -0.14 [-0.18, -0.09] 0.62 [0.53, 0.72] 0.002     0.0016
     Test  Code 0.45 0.56    0.11 [0.07, 0.15] 1.24 [1.15, 1.34] 0.002     0.0016
     Read  Code 0.63 0.72    0.09 [0.05, 0.14] 1.14 [1.07, 1.23] 0.002     0.0016
     Read  Plan 0.20 0.16 -0.04 [-0.07, -0.01] 0.79 [0.66, 0.95] 0.018     0.0120
     Read Debug 0.07 0.04 -0.03 [-0.05, -0.01] 0.59 [0.39, 0.90] 0.022     0.0130

    Transition effects of week: p75 (5) against p25 (2)
      17 transitions tested; 6 intervals exclude zero (2 rise, 4 fall); 6 below adjusted p 0.05
      [95% interval]

      from   to  p25  p75           difference             ratio     p p_adjusted
     Debug Test 0.44 0.61    0.17 [0.14, 0.21] 1.40 [1.30, 1.51] 0.002     0.0048
      Plan Code 0.65 0.82    0.17 [0.13, 0.21] 1.26 [1.19, 1.34] 0.002     0.0048
      Plan Read 0.23 0.08 -0.14 [-0.17, -0.11] 0.37 [0.28, 0.47] 0.002     0.0048
     Debug Code 0.39 0.27 -0.12 [-0.15, -0.09] 0.69 [0.62, 0.76] 0.002     0.0048
     Debug Read 0.13 0.09 -0.04 [-0.06, -0.02] 0.68 [0.56, 0.83] 0.002     0.0048
      Plan Test 0.07 0.05 -0.03 [-0.05, -0.00] 0.64 [0.43, 0.93] 0.024     0.0480

    Transition effects of progress: p75 (0.773) against p25 (0.273)
      17 transitions tested; 6 intervals exclude zero (2 rise, 4 fall); 6 below adjusted p 0.05
      [95% interval]

     from    to  p25  p75           difference             ratio     p p_adjusted
     Code  Test 0.67 0.76    0.09 [0.07, 0.10] 1.13 [1.09, 1.16] 0.002     0.0067
     Code Debug 0.19 0.14 -0.05 [-0.07, -0.04] 0.72 [0.64, 0.80] 0.002     0.0067
     Test  Plan 0.11 0.07 -0.05 [-0.06, -0.03] 0.59 [0.48, 0.70] 0.002     0.0067
     Read  Plan 0.19 0.15 -0.04 [-0.07, -0.02] 0.78 [0.64, 0.92] 0.004     0.0100
     Test Debug 0.27 0.30    0.03 [0.01, 0.05] 1.11 [1.02, 1.21] 0.016     0.0270
     Code  Read 0.08 0.06 -0.02 [-0.03, -0.01] 0.78 [0.66, 0.93] 0.006     0.0120

Skill has the clearest effect on what follows `Code`. From low to high
skill, the probability of moving to `Test` rises from 0.62 to 0.81 (AME
0.18 \[0.15, 0.21\]). The probability of moving to `Debug` falls from
0.24 to 0.09 (AME -0.15 \[-0.18, -0.12\]). Skilled students test their
code more and debug less.

The week has its largest effects on what follows `Debug` and `Plan`. In
later weeks, students move more from `Debug` to `Test` and from `Plan`
to `Code`. Position matters most after `Code`: late in a session, `Code`
leads to `Test` more often.

The change network shows the effects of skill whose interval excludes
zero. Blue solid edges become more likely with skill. Red dashed edges
become less likely.

``` r

plot(eff, term = "skill")
```

![](tutorial_rtna_files/figure-html/change-network-1.png)

Average marginal effects of skill (upper against lower quartile) with
95% confidence intervals excluding zero.

Three other plots are available. The bars show the size of each effect
with its interval.

``` r

plot(eff, type = "bars", top_n = 10)
```

![](tutorial_rtna_files/figure-html/effects-bars-1.png)

The ten largest average marginal effects per covariate with 95%
confidence intervals; a star marks an interval that excludes zero.

The dumbbell plot shows the probability at low skill and at high skill.

``` r

plot(eff, term = "skill", type = "dumbbell")
```

![](tutorial_rtna_files/figure-html/effects-dumbbell-1.png)

Effects of skill with intervals excluding zero: predicted probability at
the lower quartile (open circle) and at the upper quartile (filled
circle).

The last plot shows the three covariates side by side.

``` r

plot(eff, type = "terms", top_n = 12)
```

![](tutorial_rtna_files/figure-html/effects-terms-1.png)

The twelve transitions with the largest effect of any covariate, with
the average marginal effect of each covariate.

`Code` to `Test` depends on both skill and position. `Plan` to `Code`
and `Debug` to `Test` depend only on the week.

Other values can be compared with `values`. This example compares week 6
with week 1.

``` r

set.seed(2026)
first_last <- transition_effects(fit, term = "week", values = c(1, 6), iter = 300, cores = 8)
head(summary(first_last), 4)
```

    Transition effects of week: 6 against 1
      17 transitions tested; 6 intervals exclude zero (2 rise, 4 fall); 4 shown
      [95% interval]

      from   to    1    6           difference             ratio
      Plan Code 0.57 0.86    0.29 [0.21, 0.36] 1.50 [1.35, 1.68]
     Debug Test 0.38 0.66    0.28 [0.22, 0.34] 1.75 [1.54, 2.00]
      Plan Read 0.30 0.06 -0.24 [-0.29, -0.19] 0.19 [0.13, 0.29]
     Debug Code 0.43 0.23 -0.20 [-0.25, -0.14] 0.54 [0.45, 0.64]

From week 1 to week 6, `Plan` to `Code` rises from 0.57 to 0.86 and
`Plan` to `Read` falls from 0.30 to 0.06.

## Trajectories along a covariate

The previous section compared two values of a covariate.
[`transition_curve()`](https://pak.dynasite.org/Nestimate/reference/transition_curve.md)
shows what happens at every value in between.

``` r

set.seed(2026)
curve_week <- transition_curve(fit, term = "week", iter = 300, cores = 8)
```

``` r

print(head(summary(curve_week), 5))
```

    Change along week from 1 to 6
      20 transitions, 6 with an interval of the change that excludes zero; 5 shown
      change [95% interval]; * the interval excludes zero

      from   to week 1 week 6                 change
      Plan Code   0.57   0.86    0.29 [0.21, 0.36] *
     Debug Test   0.38   0.66    0.28 [0.22, 0.34] *
      Plan Read   0.30   0.06 -0.24 [-0.29, -0.19] *
     Debug Code   0.43   0.23 -0.20 [-0.25, -0.14] *
     Debug Read   0.14   0.08 -0.07 [-0.10, -0.03] *

The largest change is in `Plan` to `Code`, which rises from 0.57 in week
1 to 0.86 in week 6.

``` r

plot(curve_week)
```

![](tutorial_rtna_files/figure-html/curve-lines-1.png)

Predicted probabilities of the four transitions with the largest change
between week 1 and week 6, with 95% bands.

The next plot shows where students go after `Plan` and after `Debug`,
week by week. After `Plan`, they go to `Code` more and to `Read` less.

``` r

plot(curve_week, type = "composition", from = c("Plan", "Debug"))
```

![](tutorial_rtna_files/figure-html/curve-composition-1.png)

Predicted distribution of the next activity after Plan and after Debug,
by week.

## Model comparison

Do the covariates improve the model? To find out, the model is compared
with one that has no covariates.

``` r

fit_plain <- update(fit, covariates = NULL)
AIC(fit_plain, fit)
```

              df      AIC
    fit_plain 15 31668.92
    fit       60 30968.41

``` r

BIC(fit_plain, fit)
```

              df      BIC
    fit_plain 15 31784.02
    fit       60 31428.81

The AIC and the BIC are both lower with the covariates, which means a
better model. However, both treat all transitions as independent, and
transitions of the same student are not. Cross-validation avoids this
problem. It fits the models on 90% of the students and predicts the
remaining 10%, until every student has been predicted once. A lower log
loss means better predictions.

``` r

set.seed(2026)
transition_cv(fit_plain, fit, folds = 10)
```

          model parameters transitions actors  log_loss floored  difference
    1 fit_plain         15       15889    120 0.9970741       0  0.00000000
    2       fit         60       15889    120 0.9751928       0 -0.02188137
            lower       upper excludes_zero
    1          NA          NA            NA
    2 -0.02775712 -0.01570333          TRUE

The log loss falls from 0.997 to 0.975 (difference -0.022 \[-0.028,
-0.016\]). The covariates help to predict what new students will do
next.

## Sessions nested in students

Students differ from each other in ways that the covariates do not
measure. A mixed model takes this into account. With `mixed = TRUE`,
each student and each session gets its own random intercept (Baker,
1994). The covariates must stay constant within a session, so `progress`
is left out.

``` r

fit_mixed <- transition_regression(net, covariates = c("skill", "week"), actor = "student",
                                   covariate_data = students, by = "student", mixed = TRUE)
summary(fit_mixed)
```

       from transitions units converged warnings   sd_actor    sd_unit  share_actor
    1  Code        5333   720      TRUE        0 0.03186333 0.01860165 0.0003084781
    2 Debug        2362   678      TRUE        0 0.03026058 0.02951161 0.0002781892
    3  Plan        1489   676      TRUE        0 0.03490658 0.03304162 0.0003701103
    4  Read        1671   675      TRUE        0 0.03355087 0.03342707 0.0003419268
    5  Test        5034   720      TRUE        0 0.24012098 0.02432542 0.0172210437
        share_unit
    1 0.0001051344
    2 0.0002645889
    3 0.0003316189
    4 0.0003394080
    5 0.0001767339

The effects are computed in the same way and compared with those of the
first model.

``` r

set.seed(2026)
eff_mixed <- transition_effects(fit_mixed, iter = 2000, adjust = TRUE)
```

``` r

effects_agreement(subset(eff, term == "skill"), subset(eff_mixed, term == "skill"))
```

    Agreement of two transition effects tables

     measure                        a against b
     transitions compared           17
     correlation of the differences 1.00
     share with the same sign       1.00
     intervals excluding zero in a  7
     intervals excluding zero in b  8
     excluding zero in both         7
     of those, opposite signs       0
     share with the same verdict    0.94
     largest change of a limit      0.02
     mean change of a limit         0.00       

The two models give almost the same effects of skill: they correlate at
1.00 and all have the same sign. The conclusions do not change when
differences between students are taken into account.

## Model check

A good model should generate data that look like the real data.
[`simulate()`](https://rdrr.io/r/stats/simulate.html) creates new
sessions from the model.

``` r

drawn <- simulate(fit, nsim = 20, seed = 1)
head(drawn)
```

      sim sequence position student  from    to skill week progress
    1   1        1        1    S001  Plan  Code 0.699    1     0.05
    2   1        1        2    S001  Code  Test 0.699    1     0.10
    3   1        1        3    S001  Test Debug 0.699    1     0.15
    4   1        1        4    S001 Debug  Test 0.699    1     0.20
    5   1        1        5    S001  Test  Code 0.699    1     0.25
    6   1        1        6    S001  Code  Test 0.699    1     0.30

``` r

observed <- transition_data(net, covariate_data = students, by = "student")
prop.table(xtabs(~ to, data = observed))
```

    to
          Code      Debug       Plan       Read       Test
    0.35074580 0.15633457 0.06696457 0.09232803 0.33362704 

``` r

prop.table(xtabs(~ to, data = drawn))
```

    to
          Code      Debug       Plan       Read       Test
    0.35019510 0.15692932 0.06659324 0.09229026 0.33399207 

The five activities are equally common in the observed and the simulated
sessions, to within 0.001.

## Starting from a tna model

A model made with the tna package also works.
[`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md)
converts it.

``` r

prepared <- tna::prepare_data(sessions, actor = "session", action = "activity", order = "step")
model <- tna::tna(prepared)
fit_from_tna <- transition_regression(as_netobject(model), covariates = "week", actor = "student")
summary(fit_from_tna)
```

       from transitions targets parameters  deviance estimator converged
    1  Code        5333       4          6  9204.702  multinom      TRUE
    2 Debug        2362       4          6  4986.233  multinom      TRUE
    3  Plan        1489       4          6  2398.411  multinom      TRUE
    4  Read        1671       4          6  3156.577  multinom      TRUE
    5  Test        5034       4          6 11707.158  multinom      TRUE

## A second example: grades and engagement

The second example asks whether students with higher grades have
different engagement patterns. `trajectories` records whether each of
138 students was `Active`, `Average` or `Disengaged` at up to 15 time
points. The grades are simulated: students who were often `Active` and
rarely changed state got higher grades.

``` r

grades <- read.csv("https://pak.dynasite.org/Nestimate/data/rtna-grades.csv")
```

``` r

head(grades)
```

      sequence time_points active_share average_share disengaged_share switch_rate
    1        1          12        0.583         0.167            0.250       0.545
    2        2          15        0.067         0.933            0.000       0.143
    3        3          15        0.867         0.133            0.000       0.214
    4        4          15        0.667         0.333            0.000       0.500
    5        5          15        0.667         0.267            0.067       0.500
    6        6          15        0.000         0.667            0.333       0.571
      grade  mostly
    1  67.9  Active
    2  53.7 Average
    3  82.4  Active
    4  69.6  Active
    5  66.3  Active
    6  34.3 Average

``` r

aggregate(cbind(grade, switch_rate) ~ mostly, data = grades, FUN = mean)
```

          mostly    grade switch_rate
    1     Active 77.46122   0.3181837
    2    Average 53.99016   0.4283279
    3 Disengaged 51.38846   0.2705000

Students who were mostly `Active` have a mean grade of 77. Those who
were mostly `Average` have 54, and those who were mostly `Disengaged`
have 51.

Each student has only one sequence here, so `actor` is not needed.

``` r

engagement <- build_tna(trajectories)
fit_grade <- transition_regression(engagement, covariates = "grade", covariate_data = grades, by = "sequence")
summary(fit_grade)
```

            from transitions targets parameters  deviance estimator converged
    1     Active         658       3          4  753.0252  multinom      TRUE
    2    Average         751       3          4 1281.1002  multinom      TRUE
    3 Disengaged         325       3          4  587.3144  multinom      TRUE

``` r

plot(fit_grade, term = "grade", edge_label_size = 1.4)
```

![](tutorial_rtna_files/figure-html/grade-networks-1.png)

Predicted engagement networks at the lower and upper quartiles of the
grade.

``` r

set.seed(2026)
eff_grade <- transition_effects(fit_grade, iter = 500, cores = 8, adjust = TRUE)
```

``` r

print(summary(eff_grade))
```

    Transition effects of grade: p75 (73.5) against p25 (50.6)
      8 transitions tested; 8 intervals exclude zero (3 rise, 5 fall); 8 below adjusted p 0.05
      [95% interval]

           from         to  p25  p75           difference              ratio     p
     Disengaged     Active 0.07 0.62    0.55 [0.34, 0.78] 8.57 [4.91, 18.39] 0.004
         Active     Active 0.22 0.74    0.51 [0.46, 0.57]  3.28 [2.68, 4.37] 0.004
         Active    Average 0.70 0.23 -0.46 [-0.54, -0.39]  0.33 [0.28, 0.39] 0.004
        Average     Active 0.12 0.46    0.34 [0.24, 0.45]  3.92 [2.70, 5.77] 0.004
     Disengaged    Average 0.42 0.14 -0.28 [-0.41, -0.15]  0.32 [0.11, 0.63] 0.004
     Disengaged Disengaged 0.51 0.24 -0.26 [-0.45, -0.10]  0.48 [0.16, 0.81] 0.008
        Average Disengaged 0.24 0.03 -0.21 [-0.24, -0.17]  0.13 [0.06, 0.23] 0.004
        Average    Average 0.65 0.51 -0.13 [-0.25, -0.03]  0.79 [0.62, 0.94] 0.008
     p_adjusted
         0.0053
         0.0053
         0.0053
         0.0053
         0.0053
         0.0080
         0.0053
         0.0080

Students with a grade of 74 are compared with students with a grade of
51:

- They are more likely to stay `Active` (0.74 against 0.22).
- They are more likely to return from `Disengaged` to `Active` (0.62
  against 0.07).
- They are less likely to drop from `Average` to `Disengaged` (0.03
  against 0.24).

``` r

plot(eff_grade, type = "dumbbell")
```

![](tutorial_rtna_files/figure-html/grade-dumbbell-1.png)

All tested transitions: predicted probability at the lower-quartile
grade (open circle) and at the upper-quartile grade (filled circle).

``` r

plot(eff_grade)
```

![](tutorial_rtna_files/figure-html/grade-change-network-1.png)

Average marginal effects of the grade (upper against lower quartile).

``` r

set.seed(2026)
curve_grade <- transition_curve(fit_grade, term = "grade", iter = 300, cores = 8)
```

``` r

print(summary(curve_grade))
```

    Change along grade from 40 to 90
      9 transitions, 9 with an interval of the change that excludes zero
      change [95% interval]; * the interval excludes zero

           from         to grade 40 grade 90                 change
     Disengaged     Active     0.02     0.93    0.92 [0.71, 0.99] *
         Active     Active     0.09     0.93    0.84 [0.79, 0.89] *
         Active    Average     0.82     0.06 -0.77 [-0.86, -0.65] *
        Average     Active     0.04     0.73    0.69 [0.50, 0.83] *
     Disengaged    Average     0.49     0.02 -0.47 [-0.65, -0.28] *
     Disengaged Disengaged     0.49     0.05 -0.45 [-0.62, -0.23] *
        Average Disengaged     0.44     0.00 -0.43 [-0.51, -0.35] *
        Average    Average     0.52     0.26 -0.26 [-0.44, -0.05] *
         Active Disengaged     0.09     0.01 -0.08 [-0.19, -0.01] *

``` r

plot(curve_grade, type = "composition", from = c("Active", "Average", "Disengaged"))
```

![](tutorial_rtna_files/figure-html/grade-composition-1.png)

Predicted distribution of the next engagement state from each current
state, by grade.

The plot shows the same pattern over the whole range of grades. For
students in the `Average` state, the probability of becoming `Active` is
0.04 at a grade of 40 and 0.73 at a grade of 90.

``` r

fit_engagement <- update(fit_grade, covariates = NULL)
set.seed(2026)
transition_cv(fit_engagement, fit_grade, folds = 10)
```

               model parameters transitions actors  log_loss floored difference
    1 fit_engagement          6        1734    131 0.8690649       0  0.0000000
    2      fit_grade         12        1734    131 0.7675796       0 -0.1014854
           lower       upper excludes_zero
    1         NA          NA            NA
    2 -0.1209761 -0.08226897          TRUE

The grade also improves the prediction for new students: the log loss
falls from 0.87 to 0.77.

## Recovery of the simulated effects

The data of the first example were simulated, so the true effects are
known. The table shows each true effect (`true_difference`) next to its
estimate (`difference`) and its confidence interval (`lower`, `upper`).

``` r

recovered <- merge(as.data.frame(eff), truth, by = c("term", "from", "to"))
subset(recovered, built_in,
       select = c(term, from, to, true_difference, difference, lower, upper, p_adjusted))
```

           term  from    to true_difference  difference       lower       upper
    3  progress  Code  Test      0.09121576  0.08526437  0.06556892  0.10378275
    16 progress  Test  Plan     -0.04113644 -0.04607574 -0.06119471 -0.03021830
    18    skill  Code Debug     -0.11647847 -0.14849655 -0.17740525 -0.11882382
    20    skill  Code  Test      0.15857975  0.18215472  0.15324526  0.20964214
    27    skill  Read  Code      0.08778544  0.09155146  0.04895034  0.13519995
    32    skill  Test Debug     -0.09587116 -0.13526156 -0.17608157 -0.09305607
    40     week Debug  Test      0.18488855  0.17390029  0.13799274  0.21127633
    41     week  Plan  Code      0.18084719  0.17150602  0.12997700  0.21356670
    42     week  Plan  Read     -0.14518356 -0.14362516 -0.17350647 -0.11207508
        p_adjusted
    3  0.006660007
    16 0.006660007
    18 0.001598402
    20 0.001598402
    27 0.001598402
    32 0.001598402
    40 0.004795205
    41 0.004795205
    42 0.004795205

RTNA found all nine effects, each in the right direction. The estimates
are close to the true values. For example, the true effect of skill on
`Code` to `Test` is 0.16, and the estimate is 0.18. Eight of the nine
intervals contain the true value, and the ninth misses it by 0.002. Over
all 51 transitions tested, the estimates and the true values correlate
at 0.97, and 47 of the 51 intervals contain the true value.

## References

Agresti, A. (2002). *Categorical data analysis* (2nd ed.). Wiley.
https://doi.org/10.1002/0471249688

Baker, S. G. (1994). The multinomial-Poisson transformation. *The
Statistician*, 43(4), 495–504. https://doi.org/10.2307/2348134

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap methods and their
application*. Cambridge University Press.
https://doi.org/10.1017/CBO9780511802843

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Nestimate: An R
package for dynamic, probabilistic, and high order network analysis.
*Applied Psychological Measurement*.
https://doi.org/10.1177/01466216261472019

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference (LAK25)* (pp. 351–361). ACM.
https://doi.org/10.1145/3706468.3706513

Storey, J. D. (2002). A direct approach to false discovery rates.
*Journal of the Royal Statistical Society: Series B*, 64(3), 479–498.
https://doi.org/10.1111/1467-9868.00346

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement*, 49(6),
326–328. https://doi.org/10.1177/01466216251348840
