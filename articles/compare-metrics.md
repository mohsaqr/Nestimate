# Comparing sequence metrics with compare_metrics()

Do the sequences of one group differ from those of another, and do
people change from one period to the next?
[`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
in Nestimate (Saqr, López-Pernas, & Misiejuk, 2026) computes the metrics
of every sequence, such as how often the state changes or how long it
lasts, reduces them to one value per person, and tests those values with
an analysis of variance.

| Question                      | Argument | Test                             |
|-------------------------------|----------|----------------------------------|
| Do different people differ?   | `group`  | Welch’s ANOVA                    |
| Do the same people change?    | `period` | Repeated-measures ANOVA          |
| Do groups change differently? | both     | Mixed ANOVA with the interaction |

The two tests differ because the comparisons do. Groups hold different
people, so a difference between groups is judged against the differences
between people within a group. Periods hold the same people, so each
person is compared with themselves, and stable differences between
people do not count as error.

## Data

`trajectories` records the engagement state (Active, Average or
Disengaged) of 138 students in up to 15 courses of a program. It has no
grouping column, so the students are grouped here by how they started:
the most frequent state of their first three courses, which
[`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md)
returns with `burn_in = 3`.

``` r

library(Nestimate)
starts <- sequence_metrics(trajectories, burn_in = 3,
                           indices = "initial_state")
table(starts$initial_state)
```


        Active    Average Disengaged 
            50         52         34 

The group comes from the first three courses, so these are left out of
the comparison. Testing them too would compare the groups on the data
that defined them.
[`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md)
labels the first three courses `"burn-in"` and divides the rest into
three equal phases.

``` r

long <- wide_to_long(
  data.frame(student = seq_len(nrow(trajectories)),
             start = starts$initial_state, trajectories),
  id_col = "student", time_prefix = "X", time_col = "course",
  action_col = "state")
phased <- mark_phases(long, actor = "student", time = "course",
                      n = 3, burn_in = 3)
after <- subset(phased, phase != "burn-in")
```

Two students have no observed course and seven have none after the
third, which leaves 129.

## Do the groups differ?

Does the way students start tell how they continue?
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
with `group = "start"` gives one network per starting state, and
[`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
compares the sequences behind them.

``` r

by_start <- compare_metrics(
  build_network(after, method = "relative", actor = "student",
                action = "state", time = "course", group = "start"))
by_start
```

    Sequence metrics by start
      129 cases (one per student): Active 50, Average 52, Disengaged 27
      start: Welch ANOVA

    Mean (SD) and test
     Metric               Active       Average      Disengaged   F    df      p      p adj. eta sq.
     valid n              11.88 (0.85) 11.69 (1.62) 10.07 (3.85) 3.01 2, 53.3 0.058  0.058  0.103  
     dominant proportion  0.77 (0.17)  0.66 (0.15)  0.74 (0.21)  6.31 2, 62.7 0.003  0.005  0.080  
     transition rate      0.31 (0.26)  0.45 (0.20)  0.38 (0.26)  4.37 2, 58.5 0.017  0.020  0.064  
     mean spell duration  4.72 (3.94)  2.36 (1.13)  3.43 (3.37)  9.13 2, 50.7 <0.001 <0.001 0.113  
     longitudinal entropy 0.44 (0.29)  0.66 (0.23)  0.47 (0.34)  9.94 2, 62.7 <0.001 <0.001 0.122  
     complexity index     0.40 (0.25)  0.56 (0.15)  0.42 (0.28)  8.86 2, 59.2 <0.001 <0.001 0.104  

    p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")

Each row gives the mean and standard deviation of one metric per group,
the F test, its p value, the p value adjusted for the number of metrics
(Benjamini & Hochberg, 1995) and eta squared, the share of the variance
between students that the group accounts for. Welch’s (1951) test does
not assume that the groups vary equally, which matters here: the
standard deviation of the mean spell duration is 3.94 among students who
started Active and 1.13 among those who started Average.

The start accounts for 6% to 12% of the variance in how the later
courses unfold. Students who started Average are the least settled: they
change state in 45% of their later steps, against 31% of those who
started Active, and stay in a state for 2.4 courses on average, against
4.7. The number of later courses (`valid_n`) does not differ
significantly (adjusted p = 0.058), although students who started
Disengaged have the fewest, 10.1 against 11.9 and 11.7.

``` r

plot(by_start)
```

![](compare-metrics_files/figure-html/groups-plot-1.png)

Each panel shows the distribution over students, a box from the first to
the third quartile, and the mean as a white point with its value. A
bracket joins two groups that differ (p below 0.05, Holm’s correction
within the metric). Average and Active starters are joined on all five
metrics of change. Average and Disengaged starters are joined on entropy
and complexity. Active and Disengaged starters are not joined on any
metric.

The sizes of the pairwise differences are in the `"pairs"` table:

``` r

subset(summary(by_start, table = "pairs"), metric == "longitudinal_entropy",
       select = c(a, b, difference, ci_lower, ci_upper, p_adj, hedges_g))
```

             a          b  difference   ci_lower    ci_upper       p_adj   hedges_g
    13  Active    Average  0.22013871  0.1172999  0.32297756 0.000150717  0.8389645
    14  Active Disengaged  0.03405804 -0.1225617  0.19067780 0.663597010  0.1093597
    15 Average Disengaged -0.18608067 -0.3353068 -0.03685452 0.031736817 -0.6692896

`difference` is `b - a`. The entropy of Average starters is 0.22 above
that of Active starters, a large effect (Hedges’ g of 0.84), and 0.19
above that of Disengaged starters.

## Do students change over time?

`period` compares the three phases within students.

``` r

by_phase <- compare_metrics(after, period = "phase", actor = "student",
                            action = "state", time = "course")
by_phase
```

    Sequence metrics by phase
      129 cases (one per student)
      3 periods; 125 cases in all of them
      mean steps per sequence: 1 3.9, 2 3.9, 3 3.8
      phase: repeated-measures ANOVA

    Mean (SD) and test
     Metric               1           2           3           F     df         p      p adj. eta sq.
     dominant proportion  0.74 (0.21) 0.72 (0.20) 0.82 (0.21) 12.60 1.9, 241.1 <0.001 <0.001 0.092  
     transition rate      0.40 (0.35) 0.41 (0.30) 0.29 (0.36) 5.86  1.9, 238.8 0.004  0.004  0.046  
     mean spell duration  2.28 (1.16) 2.15 (1.05) 2.72 (1.28) 15.67 2.0, 243.6 <0.001 <0.001 0.112  
     longitudinal entropy 0.41 (0.31) 0.46 (0.29) 0.29 (0.33) 12.65 1.9, 241.8 <0.001 <0.001 0.093  
     complexity index     0.37 (0.27) 0.40 (0.25) 0.26 (0.30) 10.57 2.0, 242.1 <0.001 <0.001 0.079  

    p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")

The degrees of freedom are not whole numbers because they carry the
Greenhouse and Geisser (1959) correction, which is needed when changes
between some periods vary more than between others. The four students
who are missing from some phases contribute the phases they have.

All five metrics change, and all in the last phase. Students change
state in 29% of its steps, against 40% and 41% before, and their
dominant state covers 82% of it, against 74% and 72%. Engagement settles
at the end of the program.

``` r

plot(by_phase)
```

![](compare-metrics_files/figure-html/periods-plot-1.png)

The brackets show where the change lies: the last phase differs from
each of the other two on every metric, and the first two do not differ
on any.

## Do the groups change differently?

With a group and a period, the third test is the interaction. Networks
grouped by both columns are compared by both.

``` r

both <- compare_metrics(
  build_network(after, method = "relative", actor = "student",
                action = "state", time = "course",
                group = c("start", "phase")),
  indices = c("transition_rate", "mean_spell_duration",
              "longitudinal_entropy"))
both
```

    Sequence metrics by start and phase
      129 cases (one per student): Active 50, Average 52, Disengaged 27
      3 periods; 125 cases in all of them
      mean steps per sequence: 1 3.9, 2 3.9, 3 3.8
      start: Welch ANOVA on the cases in all periods; phase and interaction: repeated-measures ANOVA

    Mean (SD)
     Metric               start      1           2           3          
     transition rate      Active     0.33 (0.38) 0.31 (0.31) 0.31 (0.38)
     transition rate      Average    0.47 (0.33) 0.50 (0.25) 0.28 (0.36)
     transition rate      Disengaged 0.40 (0.32) 0.43 (0.34) 0.28 (0.35)
     mean spell duration  Active     2.65 (1.26) 2.57 (1.17) 2.74 (1.31)
     mean spell duration  Average    2.02 (1.05) 1.77 (0.67) 2.80 (1.27)
     mean spell duration  Disengaged 2.06 (1.01) 2.10 (1.16) 2.54 (1.28)
     longitudinal entropy Active     0.34 (0.34) 0.36 (0.31) 0.28 (0.29)
     longitudinal entropy Average    0.49 (0.29) 0.57 (0.20) 0.32 (0.38)
     longitudinal entropy Disengaged 0.40 (0.26) 0.44 (0.35) 0.27 (0.32)

    Tests
     Metric               Effect        F     df         p      p adj. eta sq.
     transition rate      start         2.22  2, 56.1    0.118  0.118  0.036  
     transition rate      phase         5.98  2.0, 237.1 0.003  0.003  0.047  
     transition rate      start x phase 2.18  3.9, 237.1 0.073  0.110  0.035  
     mean spell duration  start         3.49  2, 57.5    0.037  0.056  0.055  
     mean spell duration  phase         16.31 2.0, 242.0 <0.001 <0.001 0.118  
     mean spell duration  start x phase 3.54  4.0, 242.0 0.008  0.024  0.055  
     longitudinal entropy start         5.24  2, 58.4    0.008  0.024  0.074  
     longitudinal entropy phase         12.73 2.0, 238.8 <0.001 <0.001 0.094  
     longitudinal entropy start x phase 1.39  3.9, 238.8 0.239  0.239  0.022  

    p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")

``` r

plot(both)
```

![](compare-metrics_files/figure-html/both-plot-1.png)

The group effect is tested on the students with a value in all three
phases (123 for the transition rate, 125 for the other two), because a
mean over some phases would mix the group with the phases it covers. The
plot connects the means of each group over the phases. The 95% intervals
are computed within persons (Morey, 2008). Parallel lines mean that the
groups change alike.

The lines of the mean spell duration are not parallel (interaction
adjusted p = 0.024). Students who started Active hold a state for about
as long in every phase (2.65, 2.57 and 2.74 courses). Students who
started Average hold it for 2.02 and 1.77 courses in the first two
phases and for 2.80 in the last: they settle late and reach the level of
the Active starters. The interactions of the other two metrics are not
significant.

The interaction test assumes that the groups vary to a similar degree.
It rejects too often when a small group varies more than a large one.
For the mean spell duration the smallest group, Disengaged, does not
vary the most in any phase.

When an interaction is significant, the overall phase effect is an
average of different changes, and the changes of each group are the
result to report. They are in the `"pairs"` table, where `within` names
the group:

``` r

subset(summary(both, table = "pairs"),
       metric == "mean_spell_duration" & comparison == "period",
       select = c(within, a, b, difference, p_adj, hedges_g))
```

           within a b  difference        p_adj    hedges_g
    28     Active 1 2 -0.08000000 1.000000e+00 -0.06520611
    29     Active 1 3  0.09333333 1.000000e+00  0.07214952
    30     Active 2 3  0.17333333 1.000000e+00  0.13856350
    31    Average 1 2 -0.24509804 1.000000e+00 -0.27607498
    32    Average 1 3  0.81699346 2.244955e-03  0.70175875
    33    Average 2 3  1.06209150 9.057711e-06  1.04791992
    34 Disengaged 1 2  0.04166667 1.000000e+00  0.03765944
    35 Disengaged 1 3  0.67361111 1.244974e-01  0.58816670
    36 Disengaged 2 3  0.63194444 5.878970e-02  0.51942486

Average starters hold a state for 0.82 courses longer in the last phase
than in the first, and 1.06 longer than in the second. Active starters
show no significant change. Disengaged starters change in the same
direction as Average starters (0.67 and 0.63 courses), but with 24
students in both phases and a correction over the 18 pairs of the metric
the change is not significant (adjusted p = 0.124 and 0.059).

## Length matters

Most metrics depend on the length of a sequence: a longer sequence has
more room for different states, so its entropy and complexity tend to be
higher, and no spell can outlast its phase. The printed header gives the
mean steps per period for this reason. The phases here have nearly the
same length (3.9, 3.9 and 3.8 courses), and 118 of the 129 students have
four courses in each, so length is an unlikely explanation of the last
phase.

It also explains why the mean spell duration is 4.7 courses for Active
starters over all later courses and below 3 within a phase: a phase has
four courses. Compare values between phases, not between a phase and the
whole.

## Who counts as one case?

An ANOVA assumes that its cases are independent. Each student here is
one case, however many sequences they have. When people belong to teams
or classes that share the group, name the team in `actor`: the members
are averaged and a team counts once. With an event log, name the member
in `session` as well, so that each member keeps their own sequence.

## Other plots and tables

``` r

plot(by_start, type = "box")
```

![](compare-metrics_files/figure-html/box-1.png)

`type = "box"` draws boxplots and `type = "bar"` the means with their
95% intervals. [`summary()`](https://rdrr.io/r/base/summary.html)
returns the tables as data frames: `"tests"`, `"means"`, `"pairs"`, and
`"report"`, the printed table formatted for a manuscript.

``` r

knitr::kable(summary(by_start, table = "report"))
```

| Metric | Active | Average | Disengaged | F | df | p | p adj. | eta sq. |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| valid n | 11.88 (0.85) | 11.69 (1.62) | 10.07 (3.85) | 3.01 | 2, 53.3 | 0.058 | 0.058 | 0.103 |
| dominant proportion | 0.77 (0.17) | 0.66 (0.15) | 0.74 (0.21) | 6.31 | 2, 62.7 | 0.003 | 0.005 | 0.080 |
| transition rate | 0.31 (0.26) | 0.45 (0.20) | 0.38 (0.26) | 4.37 | 2, 58.5 | 0.017 | 0.020 | 0.064 |
| mean spell duration | 4.72 (3.94) | 2.36 (1.13) | 3.43 (3.37) | 9.13 | 2, 50.7 | \<0.001 | \<0.001 | 0.113 |
| longitudinal entropy | 0.44 (0.29) | 0.66 (0.23) | 0.47 (0.34) | 9.94 | 2, 62.7 | \<0.001 | \<0.001 | 0.122 |
| complexity index | 0.40 (0.25) | 0.56 (0.15) | 0.42 (0.28) | 8.86 | 2, 59.2 | \<0.001 | \<0.001 | 0.104 |

## When to use which

| Question | Function |
|----|----|
| Do groups or periods differ in how sequences unfold? | [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md) |
| Do they differ in which transitions are made? | [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md), [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md) |
| Do they differ in which patterns occur? | `sequence_patterns(group = )`, [`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md) |
| What are the metrics of each sequence? | [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md) |

A difference in metrics and a difference in networks are separate
findings. Two groups can change state equally often and move between
different states; report both when the question is whether the processes
differ.

Groups formed from the sequences themselves, such as those of
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md),
differ by construction. Their F tests describe the clusters and are not
evidence that the clusters exist.

## References

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
rate: A practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society: Series B (Methodological)*, 57(1),
289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>

Greenhouse, S. W., & Geisser, S. (1959). On methods in the analysis of
profile data. *Psychometrika*, 24(2), 95–112.
<https://doi.org/10.1007/BF02289823>

Morey, R. D. (2008). Confidence intervals from normalized data: A
correction to Cousineau (2005). *Tutorials in Quantitative Methods for
Psychology*, 4(2), 61–64. <https://doi.org/10.20982/tqmp.04.2.p061>

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Nestimate: An R
package for dynamic, probabilistic, and high order network analysis.
*Applied Psychological Measurement*.
<https://doi.org/10.1177/01466216261472019>

Welch, B. L. (1951). On the comparison of several mean values: An
alternative approach. *Biometrika*, 38(3/4), 330–336.
<https://doi.org/10.1093/biomet/38.3-4.330>
