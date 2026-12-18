# Estimate transition entropy with Bayesian credible intervals

`entropy_bayes()` puts credible intervals on the entropy quantities of
[`transition_entropy()`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md)
and on the edge-level decomposition of
[`entropy_network()`](https://pak.dynasite.org/Nestimate/reference/entropy_network.md).
Each row of the transition count matrix gets an independent Dirichlet
posterior (counts + `prior`), and Monte Carlo draws from it carry the
uncertainty of the counts into the entropy rate, the stationary entropy,
the redundancy, each state's branching entropy and stationary
probability, and every edge's entropy contribution. Each is reported as
a posterior mean with an equal-tailed credible interval. The counts are
recovered from a network, a `tna` model, a count matrix or sequence data
(see `x`); a `netobject_group` or a `group_tna` gives one result per
group.

The practical purpose is to **exclude unstable estimates**: an edge
whose contribution rests on a handful of observations has a wide
posterior, and it is flagged as not credible unless it credibly accounts
for at least `min_share` of the entropy rate. The pruned network keeps
the credible edges only, the stable entropy skeleton. The posterior
treats every transition as an independent draw from its row of a
first-order chain; whether a first-order chain describes the sequences
is a separate question, which
[`markov_order_test()`](https://pak.dynasite.org/Nestimate/reference/markov_order_test.md)
tests.

## Usage

``` r
entropy_bayes(
  x,
  prior = 0.5,
  draws = 4000,
  ci = 0.95,
  min_share = 0.01,
  base = 2,
  seed = NULL
)

# S3 method for class 'net_entropy_bayes'
print(x, digits = 3, ...)

# S3 method for class 'net_entropy_bayes_group'
print(x, ...)

# S3 method for class 'net_entropy_bayes_group'
summary(object, table = c("edges", "chain"), ...)

# S3 method for class 'net_entropy_bayes_group'
plot(x, top = 25, title = paste("Bayesian edge entropy", "contributions"), ...)

# S3 method for class 'net_entropy_bayes'
summary(object, table = c("edges", "chain"), ...)

# S3 method for class 'net_entropy_bayes'
plot(x, top = 25, title = "Bayesian edge entropy contributions", ...)
```

## Arguments

- x:

  The transition counts: a frequency `netobject`; a relative, frequency
  or co-occurrence `netobject` that carries its data, recounted with the
  network's own start and end states, concatenation, windows and one-hot
  units; a one-hot network built with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  with its data, recounted the same way (a
  [`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md)
  result is not read yet); an unscaled frequency, co-occurrence or
  reverse network without data, whose weights are the counts; a network
  without a declared method whose weights are non-negative whole
  numbers, read as counts; a `tna` model; a count matrix (non-negative
  whole numbers); or wide sequence data (a data frame or a character
  matrix) that holds a numbered run of positions (T1, T2, ...), from
  which a frequency network is built, other columns set aside with a
  message. For a frame without such a run, pass a network built with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  When a network declares its method, counts are read from that method,
  never from the values: a scaled or relative network is recounted from
  its data. An association network, or any other network whose counts
  cannot be recovered, raises an error of class `nestimate_bad_input`; a
  matrix of probabilities raises an error, and so does a network of one
  state or with no observed transition (class `nestimate_bad_input`). A
  network built with `actor_weight` raises an error of class
  `nestimate_unsupported_setting`: the posterior rests on the pooled
  counts, not on reweighted ones. A `netobject_group`, or a `group_tna`
  (read as the networks it converts to), gives one result per group. For
  the [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods: an
  `entropy_bayes()` result;
  [`print()`](https://rdrr.io/r/base/print.html) also takes a group
  result.

- prior:

  The Dirichlet concentration added to every cell of the count matrix, a
  positive number. Default `0.5` (Jeffreys).

- draws:

  The number of Monte Carlo posterior draws, at least 100. Default
  `4000`.

- ci:

  The mass of the credible intervals, between 0 and 1. Default `0.95`.

- min_share:

  The credibility threshold, a proportion in \\\[0, 1)\\: an edge is
  credible when the lower limit of the credible interval of its *share*
  of the entropy rate (`share_lower`) is greater than it. Default
  `0.01`: the edge credibly accounts for more than 1% of the entropy
  rate.

- base:

  The logarithm base, which sets the unit: `2` (default) for bits. Any
  finite number greater than 1; another value raises an error of class
  `nestimate_bad_input`.

- seed:

  An integer that makes the draws reproducible. Default `NULL`. The
  session's own random stream is left as it was; a group uses the same
  seed for every group.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html) of a result:
  decimal places of the chain-level estimates. Default `3`. A group
  result prints with three.

- ...:

  For the [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods: not
  used.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html): an
  `entropy_bayes()` result.

- table:

  For [`summary()`](https://rdrr.io/r/base/summary.html): `"edges"`
  (default), one row per edge, or `"chain"`, one row per chain-level
  quantity (entropy rate, stationary entropy, redundancy).

- top:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the most
  edges to show, those with the largest posterior mean contribution.
  Default `25`.

- title:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the plot
  title. Default `"Bayesian edge entropy contributions"`.

## Value

A `net_entropy_bayes` object, or for a `netobject_group` (or a
`group_tna`) a `net_entropy_bayes_group`: a named list of them, one per
group. [`print()`](https://rdrr.io/r/base/print.html) shows the
posterior mean and credible interval of the entropy rate, stationary
entropy and redundancy, and how many edges are credible; for a group,
each group's entropy rate.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame:
with `table = "edges"` (default) one row per edge, the `edges` field
below; with `table = "chain"` one row per chain-level quantity, the
`summary` field. For a group the tables of every group are stacked under
a `group` column, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
forest plot below in one panel per group.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` forest plot of the edges with the largest posterior mean
contributions: the mean and credible interval of each, credible edges in
Okabe-Ito blue and unstable ones in grey, with a dashed line at
`min_share` times the posterior mean entropy rate. The colour follows
`credible`, which is decided on the share of each draw; the line shows
the same threshold on the contribution scale, so it is a guide, not the
rule. The [`print()`](https://rdrr.io/r/base/print.html) methods return
their input invisibly. The object's fields:

- summary:

  Data frame, one row per chain-level quantity (`entropy_rate`,
  `stationary_entropy`, `redundancy`), with the posterior `mean`, `sd`,
  `ci_lower` and `ci_upper`.

- states:

  Data frame, one row per state: `state`; `row_entropy`,
  `row_entropy_sd`, `row_entropy_lower` and `row_entropy_upper` (the
  posterior mean, sd and credible interval of its branching entropy);
  and `stationary`, `stationary_lower` and `stationary_upper` (the
  posterior mean and credible interval of its stationary probability).

- edges:

  Data frame, one row per observed transition, sorted by `contribution`,
  largest first: `from`, `to`, `count` (the observed count);
  `contribution`, `sd`, `ci_lower` and `ci_upper` (the posterior mean,
  sd and credible interval of \\\pi_i P\_{ij} \log_b(1/P\_{ij})\\, in
  `base` units); `share`, `share_lower` and `share_upper` (the posterior
  mean and credible interval of the contribution divided by the entropy
  rate of the same draw, a proportion); and `credible`
  (`share_lower > min_share`).

- network:

  A `netobject`: the posterior-mean entropy network, every observed edge
  included, with the entropy edge style (vermilion edges, 2-digit
  labels, no minimum-weight pruning, node rings showing the posterior
  mean stationary distribution).

- model:

  A `netobject`: the pruned entropy network, posterior means where
  `credible` and `0` elsewhere, styled the same way.

- draws_entropy_rate:

  The posterior draws of the entropy rate, for further analysis or
  plotting.

- prior, draws, ci, min_share, base:

  The settings used.

- states_names:

  Character vector of state names.

## Details

With `prior > 0` the posterior puts mass on every transition, so the
contribution draws are strictly positive and a rule such as "the
interval excludes zero" would flag every edge as credible. The share
criterion is used instead: an edge is stable when it credibly carries at
least `min_share` of \\h(P)\\. An unobserved transition (count 0) gets
prior mass only; it is left out of the edge table and of both networks.
Its prior mass still enters the entropy rate of each draw, which is the
denominator of `share`, so the shares of the reported edges sum to less
than 1, and to less still the sparser the counts. On the first 300
events of `group_regulation_long` (49 observed transitions,
`prior = 0.5`) the posterior mean shares sum to about 0.90.

The posterior mean entropy rate differs from the plug-in estimate of
[`transition_entropy()`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md)
in two opposite ways: the prior pulls every row toward uniform, which
raises the entropy, and averaging over the posterior lowers it. Which
effect wins depends on the data (on the first 200 events of
`group_regulation_long` the posterior mean is above the plug-in value);
the difference is largest on sparse counts and vanishes as the counts
grow.

## References

Cover, T.M. & Thomas, J.A. (2006). *Elements of Information Theory*, 2nd
ed. Wiley.

## See also

[`transition_entropy`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md),
[`entropy_network`](https://pak.dynasite.org/Nestimate/reference/entropy_network.md),
[`bayes_compare`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md)

## Examples

``` r
net <- build_network(group_regulation_long, method = "relative",
                     actor = "Actor", action = "Action", time = "Time")
eb <- entropy_bayes(net, draws = 200, seed = 1)
eb
#> Bayesian Transition Entropy (9 states, bits; Dirichlet prior 0.5, 200 draws)
#> 
#>   entropy_rate:       2.411 [2.397, 2.425]
#>   stationary_entropy: 2.784 [2.772, 2.794]
#>   redundancy:         0.372 [0.361, 0.385]
#> 
#> Edges: 78 observed; 31 credible (share of h(P) credibly > 1%).
#> Use summary() for the edge table and plot() for the posterior.
summary(eb)
#>          from         to count contribution           sd     ci_lower
#> 1   consensus       plan  2505  0.131918612 0.0011224620 0.1298217290
#> 2        plan       plan  2304  0.129768018 0.0016507155 0.1268195214
#> 3        plan  consensus  1788  0.126668742 0.0016568962 0.1237390820
#> 4   consensus    discuss  1190  0.113042719 0.0014875404 0.1098513117
#> 5   consensus coregulate  1188  0.112886465 0.0014333686 0.1103572809
#> 6        plan    emotion   904  0.099316081 0.0016857928 0.0959889465
#> 7     discuss  consensus  1269  0.079793610 0.0012443819 0.0774749718
#> 8   consensus  consensus   519  0.073623715 0.0021730293 0.0695695387
#> 9     discuss    discuss   770  0.069673711 0.0016355277 0.0662525508
#> 10       plan    monitor   465  0.068927924 0.0017978733 0.0653304956
#> 11  consensus    emotion   460  0.068491411 0.0020831549 0.0643203224
#> 12       plan    discuss   418  0.064212867 0.0020225593 0.0601035175
#> 13    discuss  synthesis   557  0.060504401 0.0013057952 0.0581056745
#> 14    emotion   cohesion   923  0.057507105 0.0010060278 0.0554665538
#> 15    emotion  consensus   909  0.057439303 0.0010239473 0.0554707773
#> 16    discuss    emotion   418  0.052160762 0.0014312152 0.0493954251
#> 17  consensus    monitor   295  0.051404476 0.0019637765 0.0478421878
#> 18    discuss coregulate   333  0.045664262 0.0017374500 0.0420371164
#> 19 coregulate    discuss   539  0.041979287 0.0009220174 0.0403247905
#> 20    discuss      adapt   282  0.040965882 0.0014776992 0.0382986031
#> 21 coregulate       plan   471  0.040457968 0.0009149851 0.0386313903
#> 22    emotion    discuss   289  0.036608529 0.0012472774 0.0341616824
#> 23    emotion       plan   283  0.036143549 0.0013769323 0.0332336837
#> 24 coregulate    emotion   339  0.035780226 0.0010719638 0.0336551553
#> 25   cohesion  consensus   844  0.033394030 0.0007565149 0.0320877957
#> 26       plan   cohesion   155  0.032919839 0.0017135429 0.0297243536
#> 27 coregulate  consensus   265  0.031973887 0.0011273962 0.0300743517
#> 28    discuss   cohesion   188  0.031917048 0.0016227441 0.0286344432
#> 29    emotion    emotion   218  0.031175186 0.0014746797 0.0283962711
#> 30   cohesion       plan   239  0.026500819 0.0009243278 0.0247791933
#> 31    monitor    discuss   538  0.025919563 0.0006338961 0.0247091774
#> 32 coregulate    monitor   170  0.025008682 0.0011588206 0.0228836443
#> 33       plan coregulate   106  0.024781382 0.0017553169 0.0212811466
#> 34   cohesion coregulate   202  0.024420229 0.0009585042 0.0223686990
#> 35   cohesion    emotion   196  0.023980369 0.0009992101 0.0221451815
#> 36    monitor       plan   309  0.023272323 0.0006506815 0.0220451954
#> 37  consensus   cohesion    94  0.022314826 0.0017224668 0.0190163559
#> 38    monitor  consensus   228  0.020650130 0.0007999718 0.0187596523
#> 39    emotion    monitor   103  0.019088401 0.0013252693 0.0167234096
#> 40    discuss    monitor    88  0.018661755 0.0014093631 0.0159909167
#> 41    emotion coregulate    97  0.018229998 0.0013883795 0.0156132781
#> 42   cohesion    discuss   101  0.016223811 0.0010055576 0.0145509236
#> 43    monitor    emotion   130  0.015306163 0.0008511491 0.0136967701
#> 44 coregulate   cohesion    71  0.014232572 0.0012130877 0.0119238309
#> 45  synthesis  consensus   304  0.013751436 0.0005235337 0.0126941155
#> 46  consensus  synthesis    48  0.013443862 0.0015663588 0.0105491715
#> 47  synthesis      adapt   153  0.013123330 0.0005535163 0.0121476958
#> 48    monitor coregulate    83  0.011726416 0.0008758397 0.0101014060
#> 49    monitor   cohesion    80  0.011371219 0.0008542479 0.0098070470
#> 50    discuss       plan    46  0.011359873 0.0012820001 0.0087922626
#> 51   cohesion    monitor    56  0.010832399 0.0009891865 0.0087461111
#> 52      adapt  consensus   243  0.010644570 0.0004726937 0.0098455710
#> 53      adapt   cohesion   139  0.010629552 0.0004793168 0.0097568960
#> 54 coregulate coregulate    46  0.010504338 0.0011808914 0.0082555874
#> 55   cohesion   cohesion    46  0.009284573 0.0009991779 0.0074007544
#> 56  consensus      adapt    30  0.009261061 0.0013091835 0.0068483962
#> 57 coregulate  synthesis    37  0.008901658 0.0010814082 0.0071954772
#> 58 coregulate      adapt    32  0.007971738 0.0010273913 0.0059375258
#> 59      adapt    emotion    61  0.007666583 0.0005681661 0.0065020526
#> 60  synthesis       plan    49  0.007470539 0.0006675887 0.0061934433
#> 61  synthesis    emotion    46  0.007161445 0.0006856355 0.0056586873
#> 62  synthesis    discuss    41  0.006758964 0.0006925955 0.0055906596
#> 63  synthesis coregulate    29  0.005386963 0.0006961562 0.0041312088
#> 64    monitor    monitor    26  0.005315303 0.0007668270 0.0037510847
#> 65      adapt    discuss    30  0.005011433 0.0006317375 0.0039113545
#> 66    monitor  synthesis    23  0.004663001 0.0006792369 0.0034420512
#> 67  synthesis   cohesion    22  0.004415325 0.0007026097 0.0032356388
#> 68       plan  synthesis    11  0.004063876 0.0009812639 0.0023036429
#> 69    monitor      adapt    16  0.003596604 0.0006672499 0.0024441722
#> 70      adapt    monitor    17  0.003455963 0.0005737773 0.0023205579
#> 71    emotion  synthesis     8  0.002618648 0.0007860194 0.0012439719
#> 72      adapt coregulate    11  0.002600641 0.0005830001 0.0015667099
#> 73       plan      adapt     6  0.002424356 0.0008166189 0.0010335534
#> 74    emotion      adapt     7  0.002406958 0.0006927481 0.0012394851
#> 75  synthesis    monitor     8  0.002148863 0.0006393293 0.0010873266
#> 76      adapt       plan     8  0.001993466 0.0005383104 0.0010224580
#> 77   cohesion  synthesis     6  0.001962244 0.0006117324 0.0009638733
#> 78   cohesion      adapt     5  0.001666699 0.0005717191 0.0006911132
#>       ci_upper        share  share_lower share_upper credible
#> 1  0.134072115 0.0547138846 0.0537648172 0.055648844     TRUE
#> 2  0.132932245 0.0538225853 0.0524482536 0.055246097     TRUE
#> 3  0.129635182 0.0525372540 0.0511100594 0.053936786     TRUE
#> 4  0.115715076 0.0468849179 0.0454561493 0.047940690     TRUE
#> 5  0.115691712 0.0468203397 0.0456769378 0.048045683     TRUE
#> 6  0.102602345 0.0411920098 0.0397748217 0.042629256     TRUE
#> 7  0.081984163 0.0330942830 0.0321190838 0.034039991     TRUE
#> 8  0.077705647 0.0305356068 0.0287010777 0.032310272     TRUE
#> 9  0.072568565 0.0288969983 0.0274611676 0.030115821     TRUE
#> 10 0.072409522 0.0285882069 0.0271572333 0.030113806     TRUE
#> 11 0.072289023 0.0284066147 0.0265745910 0.030123787     TRUE
#> 12 0.068231810 0.0266325026 0.0249303263 0.028328742     TRUE
#> 13 0.062800226 0.0250941565 0.0241120520 0.026036985     TRUE
#> 14 0.059416191 0.0238508623 0.0230276715 0.024643305     TRUE
#> 15 0.059524984 0.0238226982 0.0230394248 0.024640452     TRUE
#> 16 0.054818743 0.0216334692 0.0204719133 0.022735069     TRUE
#> 17 0.055399323 0.0213198585 0.0198837184 0.022916950     TRUE
#> 18 0.048796058 0.0189389178 0.0174566858 0.020308142     TRUE
#> 19 0.043796020 0.0174107960 0.0166981984 0.018097251     TRUE
#> 20 0.043888229 0.0169907032 0.0158578653 0.018222128     TRUE
#> 21 0.042275514 0.0167799484 0.0160682820 0.017552524     TRUE
#> 22 0.039020575 0.0151830854 0.0142620283 0.016126092     TRUE
#> 23 0.038394982 0.0149903412 0.0137983870 0.015885647     TRUE
#> 24 0.037826387 0.0148396913 0.0139819689 0.015611418     TRUE
#> 25 0.034643226 0.0138500298 0.0133003665 0.014379924     TRUE
#> 26 0.036511815 0.0136534102 0.0122995601 0.015134056     TRUE
#> 27 0.034361912 0.0132612228 0.0124660221 0.014246352     TRUE
#> 28 0.034813726 0.0132374462 0.0118915266 0.014410330     TRUE
#> 29 0.033669725 0.0129295437 0.0117805812 0.013992189     TRUE
#> 30 0.028135902 0.0109911042 0.0103005459 0.011678197     TRUE
#> 31 0.027143330 0.0107499646 0.0102653010 0.011187517     TRUE
#> 32 0.027454480 0.0103722062 0.0094772963 0.011381382    FALSE
#> 33 0.027817645 0.0102780835 0.0088202895 0.011481748    FALSE
#> 34 0.026064791 0.0101282228 0.0092979588 0.010842784    FALSE
#> 35 0.025768929 0.0099458076 0.0091934728 0.010699654    FALSE
#> 36 0.024480782 0.0096520874 0.0091483066 0.010129836    FALSE
#> 37 0.026124451 0.0092549407 0.0079138563 0.010819069    FALSE
#> 38 0.022057990 0.0085644836 0.0078253586 0.009144362    FALSE
#> 39 0.021553666 0.0079165601 0.0069376745 0.008921311    FALSE
#> 40 0.021629826 0.0077397009 0.0066441665 0.008920609    FALSE
#> 41 0.021049996 0.0075604716 0.0064756368 0.008683810    FALSE
#> 42 0.018379257 0.0067287295 0.0060458923 0.007605633    FALSE
#> 43 0.016861020 0.0063481088 0.0057005899 0.007001555    FALSE
#> 44 0.016567785 0.0059027213 0.0049739574 0.006881145    FALSE
#> 45 0.014781890 0.0057032703 0.0052824164 0.006121034    FALSE
#> 46 0.016490659 0.0055755463 0.0043677685 0.006858567    FALSE
#> 47 0.014153789 0.0054428230 0.0050434323 0.005865324    FALSE
#> 48 0.013251805 0.0048632337 0.0041819690 0.005493831    FALSE
#> 49 0.013060424 0.0047161814 0.0040580692 0.005407534    FALSE
#> 50 0.013770091 0.0047111463 0.0036439072 0.005715030    FALSE
#> 51 0.012560284 0.0044925279 0.0036255086 0.005201886    FALSE
#> 52 0.011570818 0.0044147781 0.0040826268 0.004800925    FALSE
#> 53 0.011544473 0.0044085643 0.0040590976 0.004772842    FALSE
#> 54 0.012634432 0.0043563312 0.0034209365 0.005236350    FALSE
#> 55 0.011209592 0.0038506142 0.0030736245 0.004651775    FALSE
#> 56 0.011926294 0.0038409866 0.0028300262 0.004957848    FALSE
#> 57 0.011079534 0.0036918855 0.0029819746 0.004607329    FALSE
#> 58 0.010024573 0.0033060813 0.0024610568 0.004167996    FALSE
#> 59 0.008669286 0.0031796669 0.0027023749 0.003589942    FALSE
#> 60 0.008738365 0.0030982711 0.0025771095 0.003632500    FALSE
#> 61 0.008504725 0.0029700210 0.0023541104 0.003522046    FALSE
#> 62 0.008222595 0.0028031676 0.0023171679 0.003397008    FALSE
#> 63 0.006694802 0.0022340828 0.0017195717 0.002778423    FALSE
#> 64 0.006921963 0.0022044598 0.0015555368 0.002878788    FALSE
#> 65 0.006271006 0.0020785273 0.0016174069 0.002597010    FALSE
#> 66 0.006049249 0.0019338645 0.0014270448 0.002507753    FALSE
#> 67 0.005784747 0.0018311987 0.0013416052 0.002396288    FALSE
#> 68 0.006306107 0.0016853907 0.0009519312 0.002613671    FALSE
#> 69 0.004926899 0.0014916049 0.0010142385 0.002042669    FALSE
#> 70 0.004496347 0.0014333429 0.0009619006 0.001870937    FALSE
#> 71 0.004172017 0.0010859708 0.0005159724 0.001717686    FALSE
#> 72 0.003742743 0.0010785628 0.0006500496 0.001547368    FALSE
#> 73 0.004351786 0.0010053472 0.0004286966 0.001796563    FALSE
#> 74 0.003858334 0.0009982738 0.0005153757 0.001597659    FALSE
#> 75 0.003583409 0.0008912908 0.0004516120 0.001490013    FALSE
#> 76 0.003002777 0.0008266557 0.0004253619 0.001249245    FALSE
#> 77 0.003207769 0.0008137882 0.0004000951 0.001328308    FALSE
#> 78 0.002891065 0.0006911864 0.0002866226 0.001198802    FALSE
plot(eb)

```
