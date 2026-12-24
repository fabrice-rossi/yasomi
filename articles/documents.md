# Maps of documents

Documents are the classic data of the self-organising map: WEBSOM mapped
seven million patent abstracts by the words they use (Kohonen et al.,
2000). Described by their words, documents are sparse data: tens of
thousands of variables, of which each document uses a few dozen. Their
matrix is stored as a sparse matrix of the Matrix package, which keeps
only the non-zero values.

yasomi maps such data through their principal coordinates:
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
reduces the sparse matrix to its leading principal components, computed
by a randomised algorithm without ever making the matrix dense, and the
map is fitted to these coordinates. This is a centred version of latent
semantic analysis (Deerwester et al., 1990). This article maps the 20
Newsgroups, messages posted to twenty discussion groups of Usenet, with
a self-organising map and a generative topographic mapping.

``` r

library(yasomi)
library(Matrix)
library(ggplot2)
library(patchwork)
```

## The data

The 20 Newsgroups were collected by Lang (1995) and are distributed by
the UCI machine learning repository (Mitchell, 1997, licence CC BY 4.0).
We use the version of Rennie, which sorts the messages by date, splits
them into 11269 older messages for training and 7505 newer ones for
testing, removes the duplicates and most of the headers, and gives the
number of times each message uses each word of its vocabulary. The chunk
below keeps the words used by at least five messages and by at most half
of them, and saves the counts beside this article. It downloads them
when there is no copy.

``` r

newsgroups_file <- "newsgroups.rds"
if (!file.exists(newsgroups_file)) {
  site <- "http://qwone.com/~jason/20Newsgroups/"
  archive <- tempfile(fileext = ".tgz")
  utils::download.file(paste0(site, "20news-bydate-matlab.tgz"), archive,
    mode = "wb", quiet = TRUE
  )
  folder <- tempfile()
  utils::untar(archive, exdir = folder)
  matlab <- file.path(folder, "20news-bydate", "matlab")
  ## the counts, one line "message word count" per non-zero value
  read_part <- function(part) {
    list(
      counts = utils::read.table(file.path(matlab, paste0(part, ".data"))),
      group = scan(file.path(matlab, paste0(part, ".label")), quiet = TRUE)
    )
  }
  train <- read_part("train")
  test <- read_part("test")
  vocabulary <- readLines(paste0(site, "vocabulary.txt"))
  groups <- utils::read.table(file.path(matlab, "train.map"))[[1]]
  offset <- length(train$group)
  test$counts[[1]] <- test$counts[[1]] + offset
  counts <- rbind(train$counts, test$counts)
  counts <- sparseMatrix(
    i = counts[[1]], j = counts[[2]], x = counts[[3]],
    dims = c(offset + length(test$group), length(vocabulary)),
    dimnames = list(NULL, vocabulary)
  )
  messages <- colSums(counts > 0)
  counts <- counts[, messages >= 5 & messages <= nrow(counts) / 2]
  used <- rowSums(counts) > 0
  saveRDS(
    list(
      counts = counts[used, ],
      group = factor(groups[c(train$group, test$group)], levels = groups)[used],
      train = (seq_along(used) <= offset)[used]
    ),
    newsgroups_file,
    compress = "xz"
  )
}
newsgroups <- readRDS(newsgroups_file)
dim(newsgroups$counts)
#> [1] 18773 29338
length(newsgroups$counts@x)
#> [1] 2092358
table(newsgroups$train)
#> 
#> FALSE  TRUE 
#>  7505 11268
```

A single message uses no word of the vocabulary any more. The 18,773
messages and 29,338 words have 2,092,358 non-zero counts, 0.38% of the
matrix: dense, it would take 4.4 GB.

The twenty groups fall into six subjects, as Rennie arranges them:

``` r

group <- newsgroups$group
prefix <- sub("\\..*", "", group)
subject <- factor(
  ifelse(prefix %in% c("alt", "soc") | group == "talk.religion.misc",
    "religion",
    ifelse(prefix == "talk", "politics",
      ifelse(prefix == "comp", "computers",
        ifelse(prefix == "rec", "recreation",
          ifelse(prefix == "sci", "science", "for sale")
        )
      )
    )
  ),
  levels = c(
    "computers", "science", "for sale", "recreation", "politics",
    "religion"
  )
)
table(group, subject)[, levels(subject)]
#>                           subject
#> group                      computers science for sale recreation politics
#>   alt.atheism                      0       0        0          0        0
#>   comp.graphics                  970       0        0          0        0
#>   comp.os.ms-windows.misc        963       0        0          0        0
#>   comp.sys.ibm.pc.hardware       979       0        0          0        0
#>   comp.sys.mac.hardware          958       0        0          0        0
#>   comp.windows.x                 982       0        0          0        0
#>   misc.forsale                     0       0      964          0        0
#>   rec.autos                        0       0        0        987        0
#>   rec.motorcycles                  0       0        0        993        0
#>   rec.sport.baseball               0       0        0        991        0
#>   rec.sport.hockey                 0       0        0        997        0
#>   sci.crypt                        0     989        0          0        0
#>   sci.electronics                  0     984        0          0        0
#>   sci.med                          0     987        0          0        0
#>   sci.space                        0     985        0          0        0
#>   soc.religion.christian           0       0        0          0        0
#>   talk.politics.guns               0       0        0          0      909
#>   talk.politics.mideast            0       0        0          0      940
#>   talk.politics.misc               0       0        0          0      773
#>   talk.religion.misc               0       0        0          0        0
#>                           subject
#> group                      religion
#>   alt.atheism                   798
#>   comp.graphics                   0
#>   comp.os.ms-windows.misc         0
#>   comp.sys.ibm.pc.hardware        0
#>   comp.sys.mac.hardware           0
#>   comp.windows.x                  0
#>   misc.forsale                    0
#>   rec.autos                       0
#>   rec.motorcycles                 0
#>   rec.sport.baseball              0
#>   rec.sport.hockey                0
#>   sci.crypt                       0
#>   sci.electronics                 0
#>   sci.med                         0
#>   sci.space                       0
#>   soc.religion.christian        997
#>   talk.politics.guns              0
#>   talk.politics.mideast           0
#>   talk.politics.misc              0
#>   talk.religion.misc            627
```

## Weighting the words

Before the reduction, the counts are weighted as usual in information
retrieval (tf-idf): the logarithm of one plus the count, multiplied by
the logarithm of the number of messages divided by the number of
messages that use the word. A word used everywhere gets little weight, a
rare word a large one. Each message is then divided by its norm: the
Euclidean distance between two messages becomes a function of the cosine
of their angle, whatever their lengths. Both operations keep the matrix
sparse.

``` r

counts <- newsgroups$counts
idf <- log(nrow(counts) / colSums(counts > 0))
tfidf <- counts
tfidf@x <- log1p(tfidf@x)
tfidf <- tfidf %*% Diagonal(x = idf)
tfidf <- Diagonal(x = 1 / sqrt(rowSums(tfidf^2))) %*% tfidf
colnames(tfidf) <- colnames(counts)
train <- newsgroups$train
```

## The principal coordinates

[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
computes the first 50 principal coordinates of the training messages:

``` r

time <- system.time(reduction <- reduced_data(tfidf[train, ], rank = 50))
reduction
#> 
#> ── Principal coordinates of vector data ──
#> 
#> • 11268 observations, 29338 variables.
#> • 50 coordinates, holding 5.95% of the variance.
time[["elapsed"]]
#> [1] 2.298
```

They hold a small share of the variance: the spectrum of documents is
flat, most of their variance coming from the words that each message
alone uses. The leading axes gather the words that messages use
together, which make their subjects. Fifty coordinates map the subjects
best: the [last section](#how-many-coordinates) compares other numbers.

## The map

[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
gives the grid of the map, and
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits the map of
vector data to the coordinates, as for any vector data:

``` r

grid <- suggest_grid(reduction, topology = "hexagonal")
grid
#> Prior structure for a self-organising map: hexagonal grid of 24 x 22 units,
#> diameter 29.72.
map <- fit(som_model(grid), reduction)
map
#> 
#> ── Self-organising map ──
#> 
#> • Principal coordinates of 29338 variables: 50 coordinates, holding 5.95% of
#> the variance.
#> • Grid: hexagonal grid of 24 x 22 units, diameter 29.72.
#> • Training: batch algorithm, continuous annealing with 105 radii from 19.81
#> down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```

Each unit can be filled by the main subject of its messages (`main()` in
the formula of `planes`), its cell sized by the share of the messages of
that subject. The u-matrix beside it draws the distances between
neighbouring prototypes:

``` r

subjects_map <- autoplot(map,
  type = "components", planes = ~ main(subject),
  data = data.frame(subject = subject[train])
)
u_matrix_map <- autoplot(map, type = "u_matrix")
(subjects_map + theme(strip.text = element_blank())) + u_matrix_map &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Two maps of the same hexagonal grid side by side. On the left, each
unit is filled by the main subject of its messages, its cell sized by
the share of that subject: computers fill the upper left part of the
map, science the top middle and the centre, religion the upper right
corner, politics the right side below it, recreation the bottom middle
and right, and for sale the bottom left corner. A band of small cells of
mixed subjects crosses the lower left part. On the right, the u-matrix
is dark over most of the map, a little lighter on the right side and
along the edges, with a few bright isolated
units.](documents_files/figure-html/map-subjects-1.png)

The regions of the subjects are clear, and so are those of the groups
within them, as the next figures show. A band of units in the lower left
mixes the subjects. The borders between the subjects are not ridges of
the u-matrix, whose distances between neighbouring prototypes vary
little over the map. The Euclidean distance does not tell the subjects
apart: two neighbouring units on either side of a border are no farther
apart than two neighbouring units of the same subject. The angles
between the prototypes would mark the borders better, as the cosine
similarity used for documents, which yasomi does not offer yet
([\#202](https://github.com/fabrice-rossi/yasomi/issues/202)).

The words draw their own maps. The prototypes of a map fitted to reduced
data are expressed in the original variables, here the weights of the
words: the component planes of four words show where each subject is
discussed. They are drawn as smooth surfaces (`form = "smooth"`),
interpolated between the units:

``` r

words <- c("windows", "space", "god", "gun")
autoplot(map, type = "components", variables = words, form = "smooth") &
  theme(legend.position = "bottom")
```

![Four smooth maps of the weight of a word in the prototypes, each on
its own scale: windows, space, god and gun. Each word is heavy in a
compact region and light elsewhere: windows at the middle of the left
edge, among the computers, space above and left of the centre, among the
sciences, god in the upper right corner, with religion, and gun right of
the centre, among the
politics.](documents_files/figure-html/map-words-1.png)

A prototype lies in the subspace of the 50 principal axes: its weights
are those of the projections of the messages around its unit, smoothed
by the map, and some are slightly negative where a word is absent.

## Labels of the regions

As WEBSOM, we label the regions of the map by their characteristic
words.
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
groups the units into contiguous regions, and
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
gives the test values of the words in each region. The words are the 500
of largest total weight, whose weights fit in a dense data frame:

``` r

frequent <- order(colSums(tfidf[train, ]), decreasing = TRUE)[1:500]
frequent_data <- as.data.frame(as.matrix(tfidf[train, frequent]))
regions <- super_cluster(map, k = 12, contiguous = TRUE)
description <- describe_units(map, frequent_data, clusters = regions)
autoplot(description, n = 2) +
  theme(legend.position = "bottom")
```

![The grid of the map divided by grey borders into twelve contiguous
regions, each labelled by its two most characteristic words: key and
chip at the top, god and jesus in the upper right corner, windows and
card in the upper left, nasa and space in the middle left, gun and
people in the centre, today and were on the right, israel and american
below them, sale and thanks in the lower left, dod and car at the bottom
middle, team and game in the lower right, and soon and too, and michael
and internet, at the bottom.](documents_files/figure-html/labels-1.png)

Most regions are named by the words of a group: cryptography (`key`,
`chip`), religion (`god`, `jesus`), Windows, space, guns, the Middle
East (`israel`), sales, motorcycles (`dod`, for the Denizens of Doom, a
club of the group), and sports (`team`, `game`). Three regions get
common words (`today` and `were`, `soon` and `too`, `michael` and
`internet`): their messages share no word more than the others.

## Interactive maps

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
draws the same displays as interactive figures (see the [article on
interactive
displays](https://fabrice-rossi.github.io/yasomi/articles/interactive.md)).
The labels of the regions are those of the figure above. The tooltip of
a unit gives its region and draws the test values of the words in the
region as bars, red above the mean and blue below. A glyph draws 30
words at most: those of the largest test values of each region, here the
24 words of the labels.

``` r

som_plotly(description)
```

The component planes of one word per group, in the order of the groups,
are chosen in the menu at the top left. The tooltips draw the prototype
of each unit as a star over these twenty words, the word shown in
colour. Each word has its own region: `graphics` is concentrated in a
single unit, `hockey` and `baseball` lie side by side in the lower right
corner, and `koresh` lies just below `gun` (David Koresh led the Branch
Davidians, besieged at Waco in 1993).

``` r

group_words <- c(
  "atheism", "graphics", "windows", "scsi", "mac", "widget", "sale", "car",
  "bike", "baseball", "hockey", "encryption", "circuit", "doctor", "space",
  "church", "gun", "israel", "tax", "koresh"
)
som_plotly(map, type = "components", variables = group_words, form = "smooth")
```

## New messages

[`predict()`](https://rdrr.io/r/stats/predict.html) places new messages
on the map: given in the words of the training data, sparse or dense,
they are reduced on the axes of the training messages. Each newer
message gets the main group of the training messages of its unit:

``` r

units <- predict(map, tfidf[!train, ])$.unit
main_group <- tapply(
  group[train], factor(map$unit, levels = seq_len(grid$size)),
  function(g) names(which.max(table(g)))
)
main_subject <- tapply(
  subject[train], factor(map$unit, levels = seq_len(grid$size)),
  function(s) names(which.max(table(s)))
)
c(
  group = mean(main_group[units] == group[!train], na.rm = TRUE),
  subject = mean(main_subject[units] == subject[!train], na.rm = TRUE)
)
#>     group   subject 
#> 0.6134544 0.7989856
```

The map was fitted without the groups, and its units guess them for
messages posted later, as a classifier by the nearest prototype would.

## A generative topographic mapping

[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a
generative topographic mapping (GTM, Bishop, Svensén and Williams, 1998;
see
[`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md))
to the same coordinates. Its latent points sample the map more finely
than the units of a self-organising map:

``` r

time <- system.time(
  gtm <- fit(gtm_model(som_grid(30, 24, topology = "hexagonal")), reduction)
)
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Principal coordinates of 29338 variables: 50 coordinates, holding 5.95% of
#> the variance.
#> • Grid: hexagonal grid of 30 x 24 units, diameter 35.59.
#> • Basis: 12 Gaussian functions and a constant, on a hexagonal grid of 4 x 3
#> units, diameter 3.464, standard deviation 9.881 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 58 iterations, converged.
#> • Variance of the Gaussians: 0.0008327.
time[["elapsed"]]
#> [1] 35.535
```

The GTM is a density: each message is spread over the latent points by
their responsibilities for it, and drawn at their mean, over the
magnification factors of the mapping:

``` r

autoplot(gtm, colour = subject[train]) +
  labs(colour = "subject") +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The posterior means of the training messages on the map of the GTM,
coloured by subject, over grey bands of the magnification factors, light
in the middle of the map and darker towards its edges. Computers fill
the upper left part, science the top middle, with a line of messages
down to the bottom middle, for sale the lower left corner, recreation
the lower right part, politics the right side from the upper right
corner to the middle, and religion the right edge. A band across the
middle of the map, from the left edge to the centre, mixes all the
subjects.](documents_files/figure-html/gtm-means-1.png)

The subjects take regions of their own, as on the self-organising map,
and the messages of no clear subject spread along a band across the
middle of the map.

The main subject at each place of the map shows these regions as a
landscape. `planes` chooses the planes of a GTM by a formula, as for the
self-organising map; a factor is drawn as its main level, the subject of
largest posterior count (the sum of the responsibilities for its
messages), whose colour fades to white where several subjects mix:

``` r

autoplot(gtm,
  type = "components", planes = ~ main(subject),
  data = data.frame(subject = subject[train])
) &
  theme(strip.text = element_blank(), legend.position = "bottom")
```

![The main subject at each place of the map of the GTM, faded to white
where several subjects mix or few messages lie: computers in the upper
left part, science at the top middle, in a band from there down to the
left of the centre and at the bottom middle, for sale in the lower left
corner, recreation in a patch left of the centre and in the lower right
part, politics in the upper right corner and right of the centre, and
religion along the right edge. The colours are pale across the middle of
the map, from the left edge to the
centre.](documents_files/figure-html/gtm-subjects-1.png)

The landscape draws the regions of the subjects more clearly than the
posterior means, whose points overlap: each region keeps its colour
where its subject dominates, and the band of mixed messages across the
middle is pale. Science also reaches the bottom middle, along the line
of its messages in the previous figure.

Its component planes are those of the words, as for the self-organising
map: the mapping, evaluated anywhere on the map, is expressed in the
weights of the words. The title of each plane gives the share of the
variance of the word that the map explains. The training messages are
kept by their coordinates only, so this share is that of their
projections on the principal axes:

``` r

autoplot(gtm, type = "components", variables = words) &
  theme(legend.position = "bottom")
```

![Four smooth maps of the weight of a word in the mapping, each on its
own scale, faded to white where the messages are scarce, with their R
squared in their titles: windows (0.55) is heavy in the upper left part,
among the computers, space (0.11) just above the centre of the map,
below the science messages of the top middle, god (0.76) at the middle
of the right edge, with religion, and gun (0.40) in the upper right
corner, among the
politics.](documents_files/figure-html/gtm-words-1.png)

Each word is heavy in the region of its subject. The planes are faded
where the messages are scarce: there the mapping only interpolates
between the regions of the messages.

## How many coordinates?

The number of coordinates sets what the map sees of the messages. The
chunk below fits a map to 10, 50 and 200 coordinates, on the same grid,
and measures the share of the newer messages whose group is the main one
of their unit:

``` r

ranks <- c(10, 50, 200)
reductions <- lapply(ranks, function(rank) {
  reduced_data(tfidf[train, ], rank = rank)
})
maps <- lapply(reductions, function(reduction) {
  fit(som_model(grid), reduction)
})
guessed <- function(map) {
  main_group <- tapply(
    group[train], factor(map$unit, levels = seq_len(grid$size)),
    function(g) names(which.max(table(g)))
  )
  units <- predict(map, tfidf[!train, ])$.unit
  mean(main_group[units] == group[!train], na.rm = TRUE)
}
data.frame(
  coordinates = ranks,
  variance = vapply(reductions, function(reduction) {
    sum(reduction$sdev^2) / reduction$variance
  }, numeric(1)),
  guessed = vapply(maps, guessed, numeric(1))
)
#>   coordinates   variance   guessed
#> 1          10 0.02224483 0.5223185
#> 2          50 0.05946921 0.6134544
#> 3         200 0.14668736 0.5652581
```

Fifty coordinates guess the groups of the newer messages better than 10
and 200. The leading axes gather the words that many messages share; the
following ones gather words that fewer messages use, which separate the
messages more than their subjects. The maps show the same organisation
into subjects:

``` r

rank_maps <- lapply(seq_along(maps), function(k) {
  autoplot(maps[[k]],
    type = "components", planes = ~ main(subject),
    data = data.frame(subject = subject[train])
  ) +
    theme(strip.text = element_blank()) +
    ggtitle(paste(ranks[k], "coordinates"))
})
wrap_plots(rank_maps, nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")
```

![Three maps side by side, of 10, 50 and 200 coordinates, each unit
filled by the main subject of its messages. The three maps have the same
layout: computers in the upper left, science at the top middle, religion
in the upper right corner, politics on the right, recreation at the
bottom, for sale in the bottom left corner. On the map of 10
coordinates, for sale also has units at the top left, and science and
recreation are mixed in the middle; on the map of 200 coordinates,
science reaches the centre and politics is split by empty
units.](documents_files/figure-html/rank-maps-1.png)

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

Deerwester, S., Dumais, S. T., Furnas, G. W., Landauer, T. K. and
Harshman, R. (1990) Indexing by latent semantic analysis, *Journal of
the American Society for Information Science*, 41(6), 391–407.

Kohonen, T., Kaski, S., Lagus, K., Salojärvi, J., Honkela, J., Paatero,
V. and Saarela, A. (2000) Self organization of a massive document
collection, *IEEE Transactions on Neural Networks*, 11(3), 574–585.

Lang, K. (1995) NewsWeeder: learning to filter netnews, in: *Proceedings
of the Twelfth International Conference on Machine Learning*, pp.
331–339.

Mitchell, T. (1997) Twenty Newsgroups \[data set\], UCI Machine Learning
Repository, <https://doi.org/10.24432/C5C323>.

Rennie, J. 20 Newsgroups, <http://qwone.com/~jason/20Newsgroups/>.
