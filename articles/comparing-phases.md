# Comparing two phases of a process

Does a process run differently at its end than at its beginning? An
event log answers this when the events of each unit are divided into
phases and the phases are compared. Nestimate (Saqr, López-Pernas, &
Misiejuk, 2026) compares them at several levels, and each level answers
a question of its own.

| Level | Question | Functions |
|----|----|----|
| Description | How large are the differences, and where? | [`plot_state_frequencies()`](https://pak.dynasite.org/Nestimate/reference/plot_state_frequencies.md), [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md), [`compare_model()`](https://pak.dynasite.org/Nestimate/reference/compare_model.md) |
| Network | Which transitions differ beyond chance? | [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md), [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md), `compare_networks(test = )` |
| Sequences and states | Do the sequences, the state mix or the patterns differ? | [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md), [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md), [`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md) |
| Course | When does the change take place? | [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md), [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md) |

## Data and phases

Which events belong to the early phase, and which to the late one?
`human_long` holds the coded human turns of 429 human-AI
pair-programming sessions in 34 projects (Saqr, 2026). Each row is one
coded action. The nine codes (`code`) are grouped into three clusters
(`cluster`), which are the states used here, and `order_in_session`
orders the actions of a session.

``` r

library(Nestimate)
codes <- build_network(human_long, method = "relative", actor = "session_id",
                       action = "code", time = "order_in_session",
                       group = "cluster")
state_distribution(codes)
```

              group     state count proportion
    1     Directive   Specify  2920  0.4847278
    2     Directive   Command  2052  0.3406375
    3     Directive   Request  1052  0.1746348
    4 Metacognitive Interrupt   890  0.5106139
    5 Metacognitive   Inquire   853  0.4893861
    6    Evaluative Frustrate   939  0.3100033
    7    Evaluative   Correct   798  0.2634533
    8    Evaluative    Refine   792  0.2614724
    9    Evaluative    Verify   500  0.1650710

[`state_distribution()`](https://pak.dynasite.org/Nestimate/reference/state_distribution.md)
lists the codes of each cluster with their counts and their shares of
the cluster. `Specify` is the most frequent code and makes up 48% of the
directive actions.

[`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md)
divides the events of each session into consecutive phases of nearly
equal length and writes the phase of every event in a new column.

``` r

h <- mark_phases(human_long, actor = "session_id", time = "order_in_session",
                 n = 2, labels = c("early", "late"))
head(h)
```

      message_id   project   session_id  timestamp session_date      code       cluster code_order
    1       3439 Project_7 0086cabebd15 1772661600   2026-03-05   Specify     Directive          1
    2       3439 Project_7 0086cabebd15 1772661600   2026-03-05   Command     Directive          2
    3       3439 Project_7 0086cabebd15 1772661600   2026-03-05   Specify     Directive          3
    4       3440 Project_7 0086cabebd15 1772661600   2026-03-05 Interrupt Metacognitive          1
    5       3442 Project_7 0086cabebd15 1772661600   2026-03-05    Verify    Evaluative          1
    6       3444 Project_7 0086cabebd15 1772661600   2026-03-05   Specify     Directive          1
      order_in_session phase
    1                1 early
    2                2 early
    3                3 early
    4                4 early
    5                7 early
    6               10 early

The split is made within each session by the number of events, not by
clock time: the early phase of a session of 10 actions is its first 5,
and that of a session of 100 its first 50. With an odd number of events
the middle one goes to the late phase, so the late phase has more events
(5,509 against 5,287).

Phases can also be calendar days, weeks or months, with
`mark_phases(period = )`.

## The two networks

How does one action lead to the next in each phase?
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
with `group = "phase"` estimates one transition network per phase.

``` r

net <- build_network(h, method = "relative", actor = "session_id",
                     action = "cluster", time = "order_in_session",
                     group = "phase")
net
```

    Group Networks (2 groups, group_col: phase)

      Group  Nodes  Edges  Weights
      early  3      9      [0.105, 0.637]
      late   3      9      [0.131, 0.575]

``` r

plot(net)
```

![](comparing-phases_files/figure-html/networks-plot-1.png)

Each weight is the probability that the action at the start of the arrow
is followed by the one at its end, so the arrows leaving a state sum to
one. All nine transitions occur in both phases. A directive action is
most often followed by another directive (0.64 early, 0.58 late), and a
metacognitive action is followed by another metacognitive action with
probability 0.18 early and 0.32 late. The transition from the last early
action of a session to its first late action crosses the border and is
in neither network.

The ring around each node shows the probability that a sequence starts
in that state. Nearly every early phase starts with a directive action,
because the early phase contains the opening of the session; the late
phases start in all three states.

### The same sessions in both phases

Almost every session contributes one sequence to each phase, so the two
networks are not independent samples. Two halves of one session share
the person and the project. A test should therefore compare each session
with itself, which is what the argument `actor = "session_id"` requests
in the functions below. The comparison describes how the phases differ;
it does not say what causes the difference.

## Describing the difference

How large are the differences between the two phases, and where do they
lie? The functions of this section describe; none of them tests.

### How often does each state occur?

``` r

plot_state_frequencies(net)
```

![](comparing-phases_files/figure-html/frequencies-1.png)

    State frequencies (style = stacked, source = netobject_group)
      Total events: 10,796  |  Groups: 2  |  States: 3

    Per-group totals
        group  events  share
        early  5,287   49.0%
        late   5,509   51.0% 

    Per-state proportions (within group)
        group  state          count  share
        early  Directive      3,151  59.6%
        early  Evaluative     1,406  26.6%
        early  Metacognitive    730  13.8%
        late   Directive      2,873  52.2%
        late   Evaluative     1,623  29.5%
        late   Metacognitive  1,013  18.4% 

[`plot_state_frequencies()`](https://pak.dynasite.org/Nestimate/reference/plot_state_frequencies.md)
counts the actions of each phase and draws their shares. Directive
actions fall from 59.6% of the early phase to 52.2% of the late one.
Evaluative actions rise from 26.6% to 29.5% and metacognitive actions
from 13.8% to 18.4%. Directing the assistant remains the main activity
in both phases, with a smaller share late.

### Which transitions differ?

[`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
compares the networks edge by edge, node by node and on global metrics.

``` r

comparison <- compare_networks(net)
summary(comparison)
```

              pair network_a network_b n_cells n_differing share_higher_a share_higher_b mean_abs_diff
     early vs late     early      late       9           9           0.44           0.56          0.06
     max_abs_diff pearson spearman cosine jaccard                       top_edge top_edge_higher
             0.13    0.93     0.95   0.98    0.84 Metacognitive -> Metacognitive            late

``` r

edge_differences(comparison)
```

              pair network_a network_b          from            to weight_a weight_b  diff abs_diff
     early vs late     early      late     Directive     Directive     0.64     0.58  0.06     0.06
     early vs late     early      late     Directive    Evaluative     0.20     0.24 -0.04     0.04
     early vs late     early      late     Directive Metacognitive     0.16     0.18 -0.02     0.02
     early vs late     early      late    Evaluative     Directive     0.45     0.49 -0.04     0.04
     early vs late     early      late    Evaluative    Evaluative     0.44     0.38  0.06     0.06
     early vs late     early      late    Evaluative Metacognitive     0.10     0.13 -0.03     0.03
     early vs late     early      late Metacognitive     Directive     0.45     0.40  0.05     0.05
     early vs late     early      late Metacognitive    Evaluative     0.37     0.29  0.08     0.08
     early vs late     early      late Metacognitive Metacognitive     0.18     0.32 -0.13     0.13
     rel_diff ratio log_ratio rank_a rank_b rank_diff percentile_diff status higher
         0.05  1.11      0.04      9      9         0               0   both  early
         0.09  0.83     -0.03      4      3         1            0.11   both   late
         0.06  0.89     -0.02      2      2         0               0   both   late
         0.04  0.93     -0.02      8      8         0               0   both   late
         0.08  1.16      0.04      6      6         0               0   both  early
         0.11  0.80     -0.02      1      1         0               0   both   late
         0.06  1.13      0.04      7      7         0               0   both  early
         0.12  1.28      0.06      5      4         1            0.11   both  early
         0.27  0.57     -0.11      3      5        -2           -0.22   both   late

Every difference is `weight_a - weight_b`, early minus late, so a
negative value means that the transition is more likely late. The
networks have the same overall shape: the weights correlate at 0.93, and
the mean absolute difference is 0.06. The largest difference, 0.13, is
that of the metacognitive self-transition, whose early probability is
0.57 times the late one.

``` r

plot(comparison, type = "edges")
```

![](comparing-phases_files/figure-html/compare-edges-plot-1.png)

The edge view orders the transitions by the size of the difference. A
circle marks the early weight and a square the late one; a solid blue
line means higher early and a dashed red line higher late. Directive and
evaluative actions repeat less often late, and metacognitive actions
repeat more often, so the three states are closer to each other in
persistence than they were early.

### Which states change their position?

``` r

node_differences(comparison, measure = c("InStrength", "OutStrength"))
```

              pair network_a network_b          node     measure value_a value_b  diff abs_diff rank_a
     early vs late     early      late     Directive  InStrength    0.90    0.89  0.02     0.02      3
     early vs late     early      late    Evaluative  InStrength    0.57    0.53  0.04     0.04      2
     early vs late     early      late Metacognitive  InStrength    0.26    0.31 -0.05     0.05      1
     early vs late     early      late     Directive OutStrength    0.36    0.42 -0.06     0.06      1
     early vs late     early      late    Evaluative OutStrength    0.56    0.62 -0.06     0.06      2
     early vs late     early      late Metacognitive OutStrength    0.82    0.68  0.13     0.13      3
     rank_b higher
          3  early
          2  early
          1   late
          1   late
          2   late
          3  early

Centralities leave out self-transitions. In a transition network the
out-strength of a state is then the probability of moving to another
state. It falls for metacognitive actions from 0.82 to 0.68 and rises by
0.06 for each of the other two. In-strength changes less, by at most
0.05.

### How similar are the networks overall?

[`compare_model()`](https://pak.dynasite.org/Nestimate/reference/compare_model.md)
takes two networks, or a pair of networks from a group, and returns 22
descriptive measures of their agreement. It compares two estimated
networks, not two fitted statistical models, and tests nothing.

``` r

compare_model(net, network = FALSE)
```

    Network comparison
    ==================
    Summary metrics:
                 category               metric   value
        Weight Deviations      Mean Abs. Diff. 0.05724
        Weight Deviations    Median Abs. Diff. 0.05296
        Weight Deviations            RMS Diff. 0.06597
        Weight Deviations       Max Abs. Diff.  0.1344
        Weight Deviations Rel. Mean Abs. Diff.  0.1717
        Weight Deviations             CV Ratio   1.248
             Correlations              Pearson   0.929
             Correlations             Spearman    0.95
             Correlations              Kendall  0.8889
             Correlations             Distance  0.9031
          Dissimilarities            Euclidean  0.1979
          Dissimilarities            Manhattan  0.5151
          Dissimilarities             Canberra  0.8829
          Dissimilarities          Bray-Curtis 0.08585
          Dissimilarities            Frobenius  0.1616
             Similarities               Cosine  0.9845
             Similarities              Jaccard  0.8419
             Similarities                 Dice  0.9141
             Similarities              Overlap  0.9141
             Similarities                   RV  0.5416
     Pattern Similarities       Rank Agreement       1
     Pattern Similarities       Sign Agreement       1

The correlations lie between 0.89 and 0.95, and the cosine similarity is
0.98. The Jaccard similarity, which is the weight the networks share
divided by the weight either of them has, is 0.84. Sign agreement is 1
for any two transition networks without empty cells, because all weights
are positive. The RV coefficient (Robert & Escoufier, 1976) is the
lowest similarity, 0.54. It centres the columns of both matrices first,
so the level of the weights, which the phases share and which raises the
other similarities, does not count. The two phases are variants of one
process, not two processes.

`global_differences(comparison)` returns the same 22 measures as a
table. Use
[`compare_model()`](https://pak.dynasite.org/Nestimate/reference/compare_model.md)
for one pair and its overall agreement, and
[`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
when the edges, the nodes, more than two networks or a test are needed.

### The difference as a network

Where in the network does each phase have the stronger transitions? The
difference view draws the early weights minus the late weights as one
network.

``` r

plot(comparison, type = "difference")
```

![](comparing-phases_files/figure-html/difference-plot-1.png)

Blue arrows are stronger early and red arrows stronger late. Every arrow
into the metacognitive state is red, its own loop included: from any
state, the next action is more likely to be metacognitive in the late
phase. For two networks built separately,
[`subtract_networks()`](https://pak.dynasite.org/Nestimate/reference/subtract_networks.md)
returns the same differences as a network.

### A finer alphabet

Which codes lie behind the differences between the clusters? With three
states the whole comparison fits in nine rows. The nine codes give 81
transitions, and the heatmap view shows them at once.

``` r

net_code <- build_network(h, method = "relative", actor = "session_id",
                          action = "code", time = "order_in_session",
                          group = "phase")
```

``` r

plot(compare_networks(net_code), type = "heatmap")
```

![](comparing-phases_files/figure-html/codes-heatmap-1.png)

The directive cluster does not change as one block. `Specify` to
`Command` (+0.18), `Request` to `Specify` (+0.15) and `Command` to
`Specify` (+0.13) are more likely early, and `Command` to `Command`
(−0.13) is more likely late. Early in a session, specifications,
requests and commands alternate; late in a session, a command is
followed by another command more often. The remaining views
(`"networks"`, `"nodes"`, `"global"`, `"scatter"`) are shown in
[Comparing networks with
compare_networks()](https://pak.dynasite.org/Nestimate/articles/compare-networks.md).

## Testing the networks

Which of these differences are larger than chance would produce, and how
certain is their size?

### Which transitions differ beyond chance?

[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
shuffles the phase labels, re-estimates both networks after every
shuffle and compares the observed differences with the shuffled ones
(Saqr et al., 2025). With `actor = "session_id"`, a session with
sequences in both phases has its labels shuffled among its own sequences
only (Anderson & ter Braak, 2003; Good, 2005).

``` r

tested <- permutation(net, iter = 10000, actor = "session_id", seed = 1)
tested
```

    Grouped Permutation Test
    Groups: early vs late 

    -- early vs late --
    Permutation Test: Transition Network (relative probabilities) [directed]
      Iterations: 10000  |  Alpha: 0.05  |  Actor: session_id (429 actors)
      Nodes: 3  |  Edges tested: 9  |  Significant: 8
      Global test (networks differ overall?): M = 0.515 (p = 1e-04)  |  S = 0.134 (p = 1e-04)
      Nesting in session_id: ICC not estimable (it needs actors with two or more sequences in one network, and transition shares that vary)  |  mixed design
      Design effect (1 = nesting does not matter): edges 0.79  |  global 0.76
      Effective actors (equal-sized actors the transitions are worth): 207.5 of 429

``` r

summary(tested)
```

              group          from            to  weight_x  weight_y        diff effect_size    p_value
    1 early vs late     Directive     Directive 0.6368638 0.5752445  0.06161928    4.821469 0.00009999
    2 early vs late     Directive    Evaluative 0.2032325 0.2449210 -0.04168853   -3.529463 0.00019998
    3 early vs late     Directive Metacognitive 0.1599037 0.1798345 -0.01993075   -2.021551 0.04319568
    4 early vs late    Evaluative     Directive 0.4547582 0.4901712 -0.03541302   -1.837495 0.06929307
    5 early vs late    Evaluative    Evaluative 0.4407176 0.3792010  0.06151661    3.282857 0.00099990
    6 early vs late    Evaluative Metacognitive 0.1045242 0.1306278 -0.02610359   -2.102195 0.03469653
    7 early vs late Metacognitive     Directive 0.4494048 0.3964497  0.05295506    2.072336 0.03929607
    8 early vs late Metacognitive    Evaluative 0.3690476 0.2875740  0.08147365    3.276970 0.00099990
    9 early vs late Metacognitive Metacognitive 0.1815476 0.3159763 -0.13442871   -5.112456 0.00009999
        sig
    1  TRUE
    2  TRUE
    3  TRUE
    4 FALSE
    5  TRUE
    6  TRUE
    7  TRUE
    8  TRUE
    9  TRUE

The global test asks whether the networks differ at all. M is the sum of
the absolute differences over all cells and S the largest one. Neither
0.515 nor 0.134 was reached by any of the 10,000 shuffles (p = 0.0001,
the smallest value they can give). The networks of the two phases
differ.

The edge tests locate the difference. Eight of the nine transitions
differ at the 5% level. `effect_size` is the difference divided by the
standard deviation of the shuffled differences: the self-transitions of
the directive and the metacognitive state stand out most, 4.8 and 5.1
standard deviations from zero. Evaluative to directive does not differ
(p = 0.069).

The intraclass correlation is not estimated here. It measures how alike
the sequences of one session are within a phase, and a session has only
one sequence per phase. The last line of the output accounts for the
length of the sessions: the transitions of the 429 unequal sessions are
worth those of 207.5 sessions of equal length.

### What does `actor` change?

Does it matter that the same sessions are in both phases?
[`permutation_diagnostics()`](https://pak.dynasite.org/Nestimate/reference/permutation_diagnostics.md)
runs the test with and without `actor` and sets the results side by
side.

``` r

permutation_diagnostics(net, actor = "session_id", iter = 10000,
                        level = "edges", seed = 1)
```

               pair          from            to        diff icc null_sd_sequence null_sd_actor
    1 early vs late     Directive     Directive  0.06161928  NA       0.01460874   0.012780189
    2 early vs late     Directive    Evaluative -0.04168853  NA       0.01383811   0.011811578
    3 early vs late     Directive Metacognitive -0.01993075  NA       0.01067855   0.009859135
    4 early vs late    Evaluative     Directive -0.03541302  NA       0.02147682   0.019272441
    5 early vs late    Evaluative    Evaluative  0.06151661  NA       0.02201843   0.018738744
    6 early vs late    Evaluative Metacognitive -0.02610359  NA       0.01280316   0.012417305
    7 early vs late Metacognitive     Directive  0.05295506  NA       0.02817632   0.025553321
    8 early vs late Metacognitive    Evaluative  0.08147365  NA       0.02789609   0.024862494
    9 early vs late Metacognitive Metacognitive -0.13442871  NA       0.03014335   0.026294350
           deff p_sequence    p_actor changed
    1 0.7653306 0.00009999 0.00009999   FALSE
    2 0.7285548 0.00279972 0.00019998   FALSE
    3 0.8524195 0.06129387 0.04319568    TRUE
    4 0.8052548 0.10048995 0.06929307   FALSE
    5 0.7242829 0.00529947 0.00099990   FALSE
    6 0.9406329 0.04099590 0.03469653   FALSE
    7 0.8224816 0.06429357 0.03929607    TRUE
    8 0.7943330 0.00319968 0.00099990   FALSE
    9 0.7609251 0.00009999 0.00009999   FALSE

The observed differences are the same; the reference distribution is
not. The design effect `deff`, the variance of the shuffled differences
with `actor` divided by the variance without it, is below 1 for every
transition. Shuffling within sessions removes the stable differences
between sessions from the error, as a paired t test does, and no p-value
is larger than without `actor`. Two transitions change their conclusion:
directive to metacognitive (0.061 without `actor`, 0.043 with it) and
metacognitive to directive (0.064 against 0.039). Use `actor`. The
argument `paired = TRUE` is not an alternative here, because it needs
the same number of sequences in both networks and raises an error: the
sessions with a single action have no early phase.

When the groups hold different people, the correction usually works in
the other direction and makes the test stricter. [Nested sequences and
the permutation
test](https://pak.dynasite.org/Nestimate/articles/permutation-nested-data.md)
covers that design.

### The test inside the comparison tables

Which differences remain after correcting for the number of tests, and
do the centralities differ as well?
[`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
with `test = "permutation"` runs the same test and adds its results to
the edge, node and global tables. `adjust` corrects the p-values for the
number of tests, here with the method of Benjamini and Hochberg (1995).

``` r

evidence <- compare_networks(net, test = "permutation", iter = 10000,
                             actor = "session_id", adjust = "BH", seed = 1)
```

``` r

plot(evidence, type = "inference")
```

![](comparing-phases_files/figure-html/compare-test-plot-1.png)

The inference view draws each difference as a bar from zero with its
adjusted p-value on the right; a filled marker is significant. The same
eight transitions remain, three of them narrowly, with adjusted p-values
of 0.049: metacognitive to directive, evaluative to metacognitive and
directive to metacognitive. These three are to be reported with reserve.

``` r

node_differences(evidence, measure = c("InStrength", "OutStrength"))
```

              pair network_a network_b          node     measure value_a value_b  diff abs_diff rank_a
     early vs late     early      late     Directive  InStrength    0.90    0.89  0.02     0.02      3
     early vs late     early      late    Evaluative  InStrength    0.57    0.53  0.04     0.04      2
     early vs late     early      late Metacognitive  InStrength    0.26    0.31 -0.05     0.05      1
     early vs late     early      late     Directive OutStrength    0.36    0.42 -0.06     0.06      1
     early vs late     early      late    Evaluative OutStrength    0.56    0.62 -0.06     0.06      2
     early vs late     early      late Metacognitive OutStrength    0.82    0.68  0.13     0.13      3
     rank_b higher perm_effect perm_p perm_sig   sig    evidence
          3  early        0.55  0.871    FALSE FALSE permutation
          2  early        1.44  0.271    FALSE FALSE permutation
          1   late       -2.80  0.010     TRUE  TRUE permutation
          1   late       -4.82 <0.001     TRUE  TRUE permutation
          2   late       -3.28  0.003     TRUE  TRUE permutation
          3  early        5.11 <0.001     TRUE  TRUE permutation

The node tests come from the same shuffles. The out-strength of all
three states differs. Of the in-strengths, only that of the
metacognitive state does: it receives more from the other two states
late (0.31 against 0.26).

### How large are the differences, and how certain?

A p-value does not say how large a difference is.
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
estimates it, with a credible interval, from a Dirichlet model of the
transitions out of each state with the Jeffreys (1946) prior (Gelman et
al., 2013; Johnston & Jendoubi, 2026). With `actor`, each session has
its own network around the network of its phase, and the phases are
compared on the average session.

``` r

posterior <- bayes_compare(net, actor = "session_id", seed = 1)
summary(posterior)
```

         comparison          from            to  weight_x  weight_y    mean_x    mean_y count_x count_y
    1 early vs late     Directive     Directive 0.6368638 0.5752445 0.6402840 0.5663506    1852    1529
    2 early vs late     Directive    Evaluative 0.2032325 0.2449210 0.1980996 0.2425209     591     651
    3 early vs late     Directive Metacognitive 0.1599037 0.1798345 0.1616164 0.1911285     465     478
    4 early vs late    Evaluative     Directive 0.4547582 0.4901712 0.4624124 0.4994108     583     773
    5 early vs late    Evaluative    Evaluative 0.4407176 0.3792010 0.4273366 0.3652218     565     598
    6 early vs late    Evaluative Metacognitive 0.1045242 0.1306278 0.1102510 0.1353674     134     206
    7 early vs late Metacognitive     Directive 0.4494048 0.3964497 0.4579022 0.4128791     302     335
    8 early vs late Metacognitive    Evaluative 0.3690476 0.2875740 0.3747161 0.2990582     248     243
    9 early vs late Metacognitive Metacognitive 0.1815476 0.3159763 0.1673816 0.2880627     122     267
             diff effect_size    ci_lower     ci_upper   ci_width p_difference p_value   sig
    1  0.07393339    4.922129  0.04462201  0.103559294 0.05893729       1.0000  0.0000  TRUE
    2 -0.04442137   -3.494945 -0.06914049 -0.019516884 0.04962361       0.9998  0.0004  TRUE
    3 -0.02951201   -2.554815 -0.05210333 -0.007131711 0.04497162       0.9946  0.0108  TRUE
    4 -0.03699838   -1.710139 -0.07898925  0.005229487 0.08421874       0.9555  0.0890 FALSE
    5  0.06211477    2.821399  0.01905288  0.105325986 0.08627310       0.9975  0.0050  TRUE
    6 -0.02511639   -1.810343 -0.05211441  0.002090546 0.05420496       0.9655  0.0690 FALSE
    7  0.04502312    1.577490 -0.01190868  0.101842316 0.11375099       0.9417  0.1166 FALSE
    8  0.07565791    2.833737  0.02309722  0.127320965 0.10422375       0.9972  0.0056  TRUE
    9 -0.12068103   -4.926377 -0.16799580 -0.071496910 0.09649889       1.0000  0.0000  TRUE

``` r

plot(posterior)
```

![](comparing-phases_files/figure-html/bayes-plot-1.png)

`diff` is the posterior mean of the difference, and `p_difference` the
probability that it has the sign of its mean. An edge is flagged when
its 95% interval excludes zero and passes two small thresholds on the
size of the difference; the plot draws these edges only. Six transitions
qualify. The metacognitive self-transition is 0.12 higher late, with an
interval from 0.07 to 0.17, and the directive self-transition 0.07
higher early, from 0.04 to 0.10.

### Where the two tests disagree

Which conclusions depend on the choice of test? The permutation test
finds eight transitions and the Bayesian comparison six. Two transitions
that are significant in the first have an interval that includes zero in
the second: evaluative to metacognitive (p = 0.035; interval −0.052 to
0.002) and metacognitive to directive (p = 0.039; interval −0.012 to
0.102). Both methods leave evaluative to directive undecided.

The methods differ in two respects. The permutation test compares the
pooled networks, in which a long session contributes more transitions
than a short one, and it shuffles within sessions. The Bayesian
comparison describes the average session. It also fits each phase
separately and does not use the pairing of the two halves, which widens
its intervals. The six transitions on which both agree are supported at
the level of sessions; one of them, directive to metacognitive, passes
the adjusted permutation test only narrowly. The two others are small or
imprecise differences, and the conclusions should not depend on them.

### Sessions within projects

Does it matter that sessions are nested in projects? The 429 sessions
come from 34 projects, and sessions of one project can resemble each
other.
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
accepts nested levels, outermost first.

``` r

permutation(net, iter = 10000, actor = c("project", "session_id"), seed = 1)
```

    Grouped Permutation Test
    Groups: early vs late 

    -- early vs late --
    Permutation Test: Transition Network (relative probabilities) [directed]
      Iterations: 10000  |  Alpha: 0.05  |  Actor: project > session_id (nested)
      Nodes: 3  |  Edges tested: 9  |  Significant: 8
      Global test (networks differ overall?): M = 0.515 (p = 1e-04)  |  S = 0.134 (p = 1e-04)
      Design: project: mixed (34 actors), session_id: mixed (429 actors)
      Nesting in session_id (innermost level): ICC not estimable (it needs actors with two or more sequences in one network, and transition shares that vary)
      Design effect (1 = nesting does not matter): edges 0.80  |  global 0.76
      Effective actors (equal-sized actors the transitions are worth): 207.5 of 429

The result is the same, eight transitions and the same global test,
because the phase varies within the sessions. The labels are exchanged
at the level where they were assigned, the session, whether or not the
project is named. The second level matters when the groups are assigned
between sessions, for example to whole sessions within a project.

The project raises another question: does the change hold for the
average project, or only for the projects with many sessions? Naming the
project as the actor of
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
answers it.

``` r

by_project <- bayes_compare(net, actor = "project", seed = 1)
summary(by_project)
```

         comparison          from            to  weight_x  weight_y    mean_x    mean_y count_x count_y
    1 early vs late     Directive     Directive 0.6368638 0.5752445 0.6258696 0.5876734    1852    1529
    2 early vs late     Directive    Evaluative 0.2032325 0.2449210 0.2094259 0.2472259     591     651
    3 early vs late     Directive Metacognitive 0.1599037 0.1798345 0.1647045 0.1651007     465     478
    4 early vs late    Evaluative     Directive 0.4547582 0.4901712 0.4621354 0.4989789     583     773
    5 early vs late    Evaluative    Evaluative 0.4407176 0.3792010 0.4344465 0.3709927     565     598
    6 early vs late    Evaluative Metacognitive 0.1045242 0.1306278 0.1034181 0.1300284     134     206
    7 early vs late Metacognitive     Directive 0.4494048 0.3964497 0.4595930 0.4110512     302     335
    8 early vs late Metacognitive    Evaluative 0.3690476 0.2875740 0.3859978 0.3040376     248     243
    9 early vs late Metacognitive Metacognitive 0.1815476 0.3159763 0.1544093 0.2849112     122     267
               diff effect_size     ci_lower     ci_upper   ci_width p_difference p_value   sig
    1  0.0381961450  1.51536989 -0.012375902  0.086764330 0.09914023       0.9323  0.1354 FALSE
    2 -0.0377999661 -1.78501847 -0.078376582  0.003972203 0.08234878       0.9613  0.0774 FALSE
    3 -0.0003961789 -0.02109874 -0.037057535  0.037280835 0.07433837       0.5145  0.9710 FALSE
    4 -0.0368434830 -1.38116459 -0.089746577  0.016298498 0.10604507       0.9202  0.1596 FALSE
    5  0.0634537501  2.39679249  0.010823065  0.115706095 0.10488303       0.9893  0.0214  TRUE
    6 -0.0266102671 -1.56923921 -0.059563662  0.007156885 0.06672055       0.9410  0.1180 FALSE
    7  0.0485417632  1.07106621 -0.042586010  0.135120583 0.17770659       0.8567  0.2866 FALSE
    8  0.0819601069  1.87499477 -0.006601184  0.166631942 0.17323313       0.9667  0.0666 FALSE
    9 -0.1305018700 -3.42195214 -0.203777375 -0.052369146 0.15140823       0.9994  0.0012  TRUE

With 34 units, only two differences are credible: metacognitive actions
repeat more often late (by 0.13, interval 0.05 to 0.20), and evaluative
actions repeat less often (by 0.06, interval 0.01 to 0.12). The
directive self-transition is lower by 0.04 instead of 0.07, and its
interval includes zero. Here too the model does not use the fact that
the same projects are in both phases, so the intervals are cautious, but
they mark the limit of the evidence. The permutation test supports a
statement about these sessions. A statement about new projects is
supported for the two self-transitions alone.

## Testing sequences and states

Do the phases also differ in how each sequence unfolds, in the mix of
states and in the patterns they contain?

### Do the sequences unfold differently?

Two phases can have similar networks and still differ in how varied or
how settled each sequence is.
[`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
computes such metrics for every sequence and tests them. It detects that
the same sessions are in both phases and uses a repeated-measures
analysis of variance.

``` r

metrics <- compare_metrics(net)
metrics
```

    Sequence metrics by phase
      429 cases (one per session_id)
      2 periods; 425 cases in all of them
      mean steps per sequence: early 12.4, late 12.8
      phase: repeated-measures ANOVA

    Mean (SD) and test
     Metric               early       late        F     df     p      p adj. eta sq.
     dominant proportion  0.69 (0.17) 0.60 (0.15) 79.05 1, 424 <0.001 <0.001 0.157  
     transition rate      0.41 (0.23) 0.55 (0.22) 67.68 1, 417 <0.001 <0.001 0.140  
     mean spell duration  2.21 (0.93) 1.85 (0.84) 35.28 1, 424 <0.001 <0.001 0.077  
     longitudinal entropy 0.61 (0.30) 0.73 (0.24) 67.78 1, 424 <0.001 <0.001 0.138  
     complexity index     0.51 (0.24) 0.62 (0.18) 73.28 1, 424 <0.001 <0.001 0.147  

    p adj.: BH over the metrics. Pairwise comparisons: summary(x, table = "pairs")

``` r

plot(metrics)
```

![](comparing-phases_files/figure-html/metrics-plot-1.png)

All five metrics differ. The share of steps that change the state rises
from 0.41 to 0.55, the mean spell shortens from 2.21 to 1.85 actions,
and the dominant state covers 60% of the late phase against 69% of the
early one. Entropy and the complexity index rise accordingly. The
partial eta squared is between 0.077 and 0.157. Late phases are more
varied and less settled. The phases have nearly the same length, 12.4
and 12.8 actions on average, so length does not explain the difference.

``` r

summary(metrics, table = "pairs")
```

                    metric     a    b  difference    ci_lower    ci_upper statistic  df      p_value
    1  dominant_proportion early late -0.09140129 -0.11160746 -0.07119512 -8.891147 424 1.754214e-17
    2      transition_rate early late  0.13323212  0.10139840  0.16506583  8.226819 417 2.476364e-15
    3  mean_spell_duration early late -0.35172817 -0.46813017 -0.23532617 -5.939314 424 5.968219e-09
    4 longitudinal_entropy early late  0.13530213  0.10299919  0.16760506  8.232889 424 2.281541e-15
    5     complexity_index early late  0.11112232  0.08560786  0.13663678  8.560607 424 2.086896e-16
             p_adj   hedges_g
    1 1.754214e-17 -0.5615416
    2 2.476364e-15  0.5922745
    3 5.968219e-09 -0.3967965
    4 2.281541e-15  0.5001638
    5 2.086896e-16  0.5361537

The `"pairs"` table gives the size of each change, late minus early,
with its interval, for the sessions present in both phases. The
standardised differences are of medium size: 0.59 for the transition
rate, −0.56 for the share of the dominant state and −0.40 for the mean
spell duration. [Comparing sequence metrics with
compare_metrics()](https://pak.dynasite.org/Nestimate/articles/compare-metrics.md)
defines the metrics and covers designs with groups as well as phases.

This result complements the networks. The directive state is the most
frequent one and repeats less often late, so the sequences change state
more often, even though metacognitive actions repeat more.

### Does the state mix differ?

The bars above described the mix of states.
[`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
tests it, with methods that allow for actions nested in sessions.

``` r

mosaic_test(net, actor = "session_id",
            method = c("chisq", "rao_scott", "cmh", "gee"))
```

         method                    test statistic       df      df2      p_value     n clusters
    1     chisq                 Pearson  69.78883 2.000000       NA 7.007264e-16 10796       NA
    2 rao_scott               Rao-Scott  28.72328 1.973638 844.7172 1.156606e-12 10796      429
    3       cmh Cochran-Mantel-Haenszel  74.24399 2.000000       NA 7.553064e-17 10796      421
    4       gee                GEE Wald  58.16751 2.000000       NA 2.339297e-13 10796      429
      design_effect icc note
    1            NA  NA <NA>
    2      1.214848  NA <NA>
    3            NA  NA <NA>
    4            NA  NA <NA>

Pearson’s test treats the 10,796 actions as independent. The other three
do not: Rao and Scott (1984) correct the statistic for the design
effect, here 1.21; the Cochran-Mantel-Haenszel test compares the phases
within each session (Landis, Heyman, & Koch, 1978); and the Wald test
uses a covariance estimated from the sessions (Liang & Zeger, 1986). All
four reject the hypothesis that the mix is the same. The
Cochran-Mantel-Haenszel test fits this design best, because every
session is compared with itself. It uses the 421 sessions that can
contribute to such a comparison.

``` r

mosaic_plot(net, nested = TRUE, actor = "session_id", values = TRUE)
```

![](comparing-phases_files/figure-html/mosaic-plot-1.png)

The width of a column is the share of the actions in that phase and the
height of a tile the share of the state. The fill is the residual,
adjusted for the clustering: blue tiles hold more actions than expected
if phase and state were independent, red tiles fewer. The directive
state (6.9 early) and the metacognitive state (6.0 late) account for
most of the association, and the evaluative state for less (2.9).

### Which patterns are more frequent in one phase?

A network holds single steps.
[`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md)
compares longer runs of consecutive actions. The nine codes are used
here, since three states give few distinct patterns.

``` r

set.seed(1)
patterns <- sequence_compare(net_code, sub = 2:3, min_freq = 25, iter = 1000,
                             actor = "session_id")
print(patterns, n = 5)
```

    Sequence Comparison  [68 patterns | 2 groups: early, late]
      Lengths: 2, 3  |  min_freq: 25  |  permutation: 1000 iter (fdr), actor: session_id (429 actors, mixed)

     pattern                   group count prop resid  effect p      
     Specify->Command          early 518   0.11  12.48 21.33  0.00485
     Specify->Command          late  210   0.04 -12.48 21.33  0.00485
     Specify->Command->Specify early 224   0.05  10.99 16.60  0.00485
     Specify->Command->Specify late   51   0.01 -10.99 16.60  0.00485
     Command->Request->Specify early 177   0.04   9.94 15.95  0.00485
     Command->Request->Specify late   38   0.01  -9.94 15.95  0.00485
     Command->Request          early 212   0.04   7.52 12.75  0.00485
     Command->Request          late   90   0.02  -7.52 12.75  0.00485
     Command->Specify          early 337   0.07   7.10 11.43  0.00485
     Command->Specify          late  190   0.04  -7.10 11.43  0.00485
      ... and 63 more patterns (126 rows); summary() returns them all

``` r

plot(patterns)
```

![](comparing-phases_files/figure-html/patterns-plot-1.png)

`sub` sets the lengths of the patterns and `min_freq` the count they
must reach in each phase. The labels are shuffled within sessions, and
the p-values are adjusted over the 68 patterns tested. The residuals are
those of Haberman (1973), positive where a pattern is more frequent than
independence of pattern and phase predicts. `Specify->Command` occurs
518 times early and 210 times late, and `Specify->Command->Specify` 224
and 51 times. Eight of the ten patterns drawn are more frequent early,
and all eight contain a directive code. `Inquire->Command` and
`Request->Command` are more frequent late.

The early phase follows a routine of specifying, commanding and
requesting that is less frequent late. This is the detail behind the
weaker directive self-transition of the cluster network. For other
lengths, support counts and gapped patterns see [Comparing sequences
between
groups](https://pak.dynasite.org/Nestimate/articles/sequence-comparison.md).

## When does the change take place?

Two halves show that a process changed, not whether it changed gradually
or at one point. The functions below follow the whole session, so they
take a network of undivided sessions, without `group`.

### The states by quarter of the session

In which part of the session does each state become harder or easier to
leave?
[`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
traces how hard each state is to leave. The depth of a state is the
logarithm of its expected stay, $`-\log(1 - P_{ii})`$, where $`P_{ii}`$
is its self-transition (Kramers, 1940). With `periods`, it estimates the
depth in each period recorded in the data, here the quarters of a
session, and resamples whole sessions for the intervals.

``` r

quarters <- mark_phases(human_long, actor = "session_id",
                        time = "order_in_session", n = 4, name = "quarter")
whole <- build_network(quarters, method = "relative", actor = "session_id",
                       action = "cluster", time = "order_in_session")
by_quarter <- landscape_trend(whole, periods = "quarter", iter = 1000,
                              seed = 1)
summary(by_quarter)
```

         group   along value label feature         state     depth  ci_lower  ci_upper n_from    dwell
    1  network quarter     1     1    well     Directive 1.2507103 1.1784748 1.3334810   1460 3.492823
    2  network quarter     1     1    well    Evaluative 0.6085898 0.5123341 0.7183387    408 1.837838
    3  network quarter     1     1    well Metacognitive 0.1706255 0.1212309 0.2272332    255 1.186047
    4  network quarter     2     2    well     Directive 0.7730461 0.7148549 0.8361852   1159 2.166355
    5  network quarter     2     2    well    Evaluative 0.5798185 0.5138117 0.6491870    800 1.785714
    6  network quarter     2     2    well Metacognitive 0.2080644 0.1412579 0.2868193    362 1.231293
    7  network quarter     3     3    well     Directive 0.8173668 0.7487859 0.8925659   1130 2.264529
    8  network quarter     3     3    well    Evaluative 0.5369062 0.4710816 0.6134307    751 1.710706
    9  network quarter     3     3    well Metacognitive 0.3575010 0.2620148 0.4615678    346 1.429752
    10 network quarter     4     4    well     Directive 0.8924576 0.8236832 0.9603471   1306 2.441121
    11 network quarter     4     4    well    Evaluative 0.4208670 0.3694914 0.4719906    687 1.523282
    12 network quarter     4     4    well Metacognitive 0.4204510 0.3498923 0.4954963    437 1.522648

``` r

plot(by_quarter)
```

![](comparing-phases_files/figure-html/quarters-plot-1.png)

`dwell` is the expected stay in actions. The states change at different
times. A run of directive actions lasts 3.5 actions in the first quarter
and 2.2 in the second, and lengthens slightly after that, to 2.4 in the
fourth. The fall in directive persistence is therefore a property of the
opening, not a gradual decline. The stay in the metacognitive state
rises from 1.2 in the first two quarters to 1.4 in the third and 1.5 in
the fourth: it grows in the second half. The stay in the evaluative
state shortens from 1.8 to 1.5, mostly in the last quarter.

The early-late contrast combines these changes. Its directive part
compares an opening with the rest of the session, and its metacognitive
part a development that continues to the end.

### The states by position

How many actions does the opening last? Quarters adapt to the length of
each session. A sliding window counts positions from the start instead.
The default window, 20% of the longest session, is too wide to show a
short opening, so the window is set to 5 positions.

``` r

by_position <- landscape_trend(whole, window = 5L, iter = 1000, seed = 1)
```

``` r

plot(by_position)
```

![](comparing-phases_files/figure-html/positions-plot-1.png)

The depth of the directive state falls from the first window, positions
1 to 5, to the third, positions 3 to 7, and later stays between about
0.7 and 0.9. The opening run of directive actions is therefore a matter
of the first few actions. The metacognitive state deepens from about
position 12 to position 20. The bands then widen, because only the
longer sessions reach these positions; the later windows describe long
sessions, not late phases. The plot leaves out the windows with under
10% of the transitions of the fullest one, and its caption counts them.
[Stability of
engagement](https://pak.dynasite.org/Nestimate/articles/stability-landscapes.md)
describes the method.

### A special case: leaving out the opening

Do the two phases still differ when the opening is not counted? The
early phase contains the opening, so the two are mixed in the comparison
above. The argument `burn_in` sets the first actions of each session
apart, here the first five, and divides the remaining ones into early
and late. A session of 15 actions then has 5 actions in the burn-in, 5
in the early phase and 5 in the late one.

``` r

settled <- mark_phases(human_long, actor = "session_id",
                       time = "order_in_session", burn_in = 5,
                       labels = c("early", "late"))
net_settled <- build_network(settled, method = "relative",
                             actor = "session_id", action = "cluster",
                             time = "order_in_session", group = "phase")
```

``` r

plot(compare_networks(net_settled), type = "edges", pair = c("early", "late"))
```

![](comparing-phases_files/figure-html/burn-in-plot-1.png)

The directive self-transition no longer differs: it is 0.56 early and
0.57 late, against 0.64 and 0.58 with the opening included. The
metacognitive self-transition still rises, from 0.21 to 0.33. The first
difference comes from the opening and the second does not. Most
comparisons need no burn-in; it is for processes whose start is known,
or shown as here, to differ from the rest. Sessions of five actions or
fewer consist of the burn-in alone and are not part of this comparison.

### The predictability of the whole process

When does the next action become less predictable?
[`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md)
follows one number for all states: the entropy of the next action given
the current one, in bits (Krejtz et al., 2025; Cover & Thomas, 2006). It
pools the transitions of all sessions in the order of their position and
moves a window of 500 transitions over them. A low value means that the
next action is predictable.

``` r

entropy <- entropy_trajectory(whole, window = 500, step = 100)
summary(entropy)
```

      group windows     mean       sd       min      max     first     last  change
    1   all      99 1.353372 0.221886 0.3788933 1.476009 0.4588137 1.434794 0.97598

``` r

plot(entropy, iter = 1000, seed = 1)
```

![](comparing-phases_files/figure-html/entropy-plot-1.png)

The first window has an entropy of 0.46 bits and the last 1.43; the
maximum for three states is $`\log_2 3 = 1.58`$. The band is a bootstrap
over sessions (Davison & Hinkley, 1997). The rise takes place within the
first six or seven positions, and the trend is nearly level afterwards.
Sessions open in a predictable way, become less predictable within a few
actions, and stay so. The entropy does not show the late growth of
metacognitive persistence, since it sums over states that change in
opposite directions. The landscape shows which states change, and the
entropy whether the process as a whole does.

## What the comparisons show together

The sessions open with a run of directive actions in which
specifications, commands and requests alternate. This opening accounts
for the stronger directive self-transition of the early phase, and it is
the only part of the session in which the next action is predictable.
The second change is later and slower: metacognitive actions become more
frequent and more persistent. Their self-transition rises from 0.18 to
0.32, the largest difference between the networks, and it holds at the
level of sessions and of projects.

## When to use which

| Question | Function |
|----|----|
| How are the events divided into phases? | [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md) |
| How often does each state occur in each phase? | [`plot_state_frequencies()`](https://pak.dynasite.org/Nestimate/reference/plot_state_frequencies.md) |
| Does the state mix differ? | [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md), [`mosaic_plot()`](https://pak.dynasite.org/Nestimate/reference/mosaic_plot.md) |
| Which transitions and centralities differ, and by how much? | [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md) |
| How similar are two networks overall? | [`compare_model()`](https://pak.dynasite.org/Nestimate/reference/compare_model.md) |
| What does the difference look like as a network? | `plot(type = "difference")` of a [`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md) result |
| Which transitions differ beyond chance? | [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md), or `compare_networks(test = "permutation")` for one set of tables |
| How large is each difference, and how certain? | [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md) |
| Do sequences become more varied or more settled? | [`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md) |
| Which longer patterns are more frequent in one phase? | [`sequence_compare()`](https://pak.dynasite.org/Nestimate/reference/sequence_compare.md) |
| When does each state change? | [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md) |
| Do the phases differ when the opening is left out? | `mark_phases(burn_in = )` |
| When does the process become more or less predictable? | [`entropy_trajectory()`](https://pak.dynasite.org/Nestimate/reference/entropy_trajectory.md) |

One description and one test are enough when the question concerns the
transitions:
[`compare_networks()`](https://pak.dynasite.org/Nestimate/reference/compare_networks.md)
for the sizes and
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
with `actor` for the evidence. Add
[`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)
when the size of a difference matters or when the conclusion is meant
for the average session, team or project, and report the edges on which
the two disagree. Add
[`compare_metrics()`](https://pak.dynasite.org/Nestimate/reference/compare_metrics.md)
when the claim is about sequences, such as that they become more varied,
because a network does not show it. Run
[`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)
with the network test when the state mix may differ: a state can become
more frequent without a change in how it is left. Run
[`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
whenever two phases differ, because the split into halves cannot tell a
gradual change from a distinct opening.

## References

Anderson, M. J., & ter Braak, C. J. F. (2003). Permutation tests for
multi-factorial analysis of variance. *Journal of Statistical
Computation and Simulation*, 73(2), 85–113.
<https://doi.org/10.1080/00949650215733>

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
rate: A practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society: Series B (Methodological)*, 57(1),
289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>

Cover, T. M., & Thomas, J. A. (2006). *Elements of information theory*
(2nd ed.). Wiley. <https://doi.org/10.1002/047174882X>

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap methods and their
application*. Cambridge University Press.
<https://doi.org/10.1017/CBO9780511802843>

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., &
Rubin, D. B. (2013). *Bayesian data analysis* (3rd ed.). CRC Press.

Good, P. (2005). *Permutation, parametric and bootstrap tests of
hypotheses*. Springer. <https://doi.org/10.1007/b138696>

Haberman, S. J. (1973). The analysis of residuals in cross-classified
tables. *Biometrics*, 29(1), 205–220. <https://doi.org/10.2307/2529686>

Jeffreys, H. (1946). An invariant form for the prior probability in
estimation problems. *Proceedings of the Royal Society of London. Series
A*, 186(1007), 453–461. <https://doi.org/10.1098/rspa.1946.0056>

Johnston, L., & Jendoubi, T. (2026). How delivery mode reshapes resource
engagement: A Bayesian differential network analysis. *TNA Workshop
2026*.

Kramers, H. A. (1940). Brownian motion in a field of force and the
diffusion model of chemical reactions. *Physica*, 7(4), 284–304.
<https://doi.org/10.1016/S0031-8914(40)90098-2>

Krejtz, K., Hughes, C. J., Stasiak, I., Duchowski, A., & Krejtz, I.
(2025). Real-time mobile transition matrix entropy based on eye and head
movements. In *Proceedings of the 2025 Symposium on Eye Tracking
Research and Applications (ETRA ’25)* (pp. 1–8). ACM.
<https://doi.org/10.1145/3715669.3723128>

Landis, J. R., Heyman, E. R., & Koch, G. G. (1978). Average partial
association in three-way contingency tables: A review and discussion of
alternative tests. *International Statistical Review*, 46(3), 237–254.
<https://doi.org/10.2307/1402373>

Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13–22.
<https://doi.org/10.1093/biomet/73.1.13>

Rao, J. N. K., & Scott, A. J. (1984). On chi-squared tests for multiway
contingency tables with cell proportions estimated from survey data.
*The Annals of Statistics*, 12(1), 46–60.
<https://doi.org/10.1214/aos/1176346391>

Robert, P., & Escoufier, Y. (1976). A unifying tool for linear
multivariate statistical methods: The RV-coefficient. *Journal of the
Royal Statistical Society: Series C (Applied Statistics)*, 25(3),
257–265. <https://doi.org/10.2307/2347233>

Saqr, M. (2026). *Coded turns of human-AI vibe coding sessions* \[Data
set\]. Zenodo. <https://doi.org/10.5281/zenodo.24528524>

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Nestimate: An R
package for dynamic, probabilistic, and high order network analysis.
*Applied Psychological Measurement*.
<https://doi.org/10.1177/01466216261472019>

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference (LAK25)* (pp. 351–361). ACM.
<https://doi.org/10.1145/3706468.3706513>
