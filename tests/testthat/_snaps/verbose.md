# fit() reports its training: numeric continuous

    Code
      map <- fit(model, typed, verbose = TRUE)
    Message
      i Continuous annealing over 20 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 0.675802
      * Radius 2.107: error 1.12614
      * Radius 1.918: error 0.773625
      * Radius 1.74: error 0.686647
      * Radius 1.572: error 0.642512
      * Radius 1.415: error 0.601505
      * Radius 1.268: error 0.563003
      * Radius 1.129: error 0.529426
      * Radius 0.9994: error 0.494802
      * Radius 0.8774: error 0.469508
      * Radius 0.7628: error 0.447196
      * Radius 0.6552: error 0.426145
      * Radius 0.5541: error 0.397609
      * Radius 0.4593: error 0.377124
      * Radius 0.3702: error 0.35926
      * Radius 0.2865: error 0.344706
      * Radius 0.208: error 0.333615
      * Radius 0.1343: error 0.325852
      * Radius 0.06501: error 0.320787
      * Radius 0: error 0.315594
      v Final quantisation error: 0.303082.

# fit() reports its training: numeric stepwise

    Code
      map <- fit(model, typed, verbose = TRUE)
    Message
      i Stepwise annealing over 7 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 0.83208 after 6 epochs (stable)
      * Radius 1.711: error 0.639121 after 2 epochs (stable)
      * Radius 1.221: error 0.51382 after 3 epochs (stable)
      * Radius 0.8192: error 0.4263 after 3 epochs (stable)
      * Radius 0.4902: error 0.364555 after 2 epochs (stable)
      * Radius 0.2207: error 0.326926 after 1 epoch (stable)
      * Radius 0: error 0.303082 after 2 epochs (stable)
      v Final quantisation error: 0.303082.

# fit() reports its training: relational continuous

    Code
      map <- fit(model, typed, verbose = TRUE)
    Message
      i Continuous annealing over 20 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 0.675802
      * Radius 2.107: error 1.12614
      * Radius 1.918: error 0.773625
      * Radius 1.74: error 0.686647
      * Radius 1.572: error 0.642512
      * Radius 1.415: error 0.601505
      * Radius 1.268: error 0.563003
      * Radius 1.129: error 0.529426
      * Radius 0.9994: error 0.494802
      * Radius 0.8774: error 0.469508
      * Radius 0.7628: error 0.447196
      * Radius 0.6552: error 0.426145
      * Radius 0.5541: error 0.397609
      * Radius 0.4593: error 0.377124
      * Radius 0.3702: error 0.35926
      * Radius 0.2865: error 0.344706
      * Radius 0.208: error 0.333615
      * Radius 0.1343: error 0.325852
      * Radius 0.06501: error 0.320787
      * Radius 0: error 0.315594
      v Final quantisation error: 0.303082.

# fit() reports its training: relational stepwise

    Code
      map <- fit(model, typed, verbose = TRUE)
    Message
      i Stepwise annealing over 7 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 0.83208 after 6 epochs (stable)
      * Radius 1.711: error 0.639121 after 2 epochs (stable)
      * Radius 1.221: error 0.51382 after 3 epochs (stable)
      * Radius 0.8192: error 0.4263 after 3 epochs (stable)
      * Radius 0.4902: error 0.364555 after 2 epochs (stable)
      * Radius 0.2207: error 0.326926 after 1 epoch (stable)
      * Radius 0: error 0.303082 after 2 epochs (stable)
      v Final quantisation error: 0.303082.

# fit() reports its training: kernel continuous

    Code
      map <- fit(model, typed, verbose = TRUE)
    Message
      i Continuous annealing over 20 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 0.675802
      * Radius 2.107: error 1.12614
      * Radius 1.918: error 0.773625
      * Radius 1.74: error 0.686647
      * Radius 1.572: error 0.642512
      * Radius 1.415: error 0.601505
      * Radius 1.268: error 0.563003
      * Radius 1.129: error 0.529426
      * Radius 0.9994: error 0.494802
      * Radius 0.8774: error 0.469508
      * Radius 0.7628: error 0.447196
      * Radius 0.6552: error 0.426145
      * Radius 0.5541: error 0.397609
      * Radius 0.4593: error 0.377124
      * Radius 0.3702: error 0.35926
      * Radius 0.2865: error 0.344706
      * Radius 0.208: error 0.333615
      * Radius 0.1343: error 0.325852
      * Radius 0.06501: error 0.320787
      * Radius 0: error 0.315594
      v Final quantisation error: 0.303082.

# fit() reports its training: kernel stepwise

    Code
      map <- fit(model, typed, verbose = TRUE)
    Message
      i Stepwise annealing over 7 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 0.83208 after 6 epochs (stable)
      * Radius 1.711: error 0.639121 after 2 epochs (stable)
      * Radius 1.221: error 0.51382 after 3 epochs (stable)
      * Radius 0.8192: error 0.4263 after 3 epochs (stable)
      * Radius 0.4902: error 0.364555 after 2 epochs (stable)
      * Radius 0.2207: error 0.326926 after 1 epoch (stable)
      * Radius 0: error 0.303082 after 2 epochs (stable)
      v Final quantisation error: 0.303082.

# fit() reports its training with Heskes' rule

    Code
      map <- fit(model, data$train, verbose = TRUE)
    Message
      i Continuous annealing over 20 radii, gaussian (normalised) neighbourhood, heskes assignment rule.
      * Radius 2.309: error 3.05603
      * Radius 2.107: error 0.965501
      * Radius 1.918: error 0.961546
      * Radius 1.74: error 0.930276
      * Radius 1.572: error 0.85805
      * Radius 1.415: error 0.803225
      * Radius 1.268: error 0.76847
      * Radius 1.129: error 0.742659
      * Radius 0.9994: error 0.690864
      * Radius 0.8774: error 0.589903
      * Radius 0.7628: error 0.532885
      * Radius 0.6552: error 0.515087
      * Radius 0.5541: error 0.506649
      * Radius 0.4593: error 0.483359
      * Radius 0.3702: error 0.456889
      * Radius 0.2865: error 0.45014
      * Radius 0.208: error 0.43821
      * Radius 0.1343: error 0.416735
      * Radius 0.06501: error 0.382601
      * Radius 0: error 0.326559
      v Final quantisation error: 0.28197.

---

    Code
      map <- fit(raw, data$train, verbose = TRUE)
    Message
      i Continuous annealing over 4 radii, gaussian neighbourhood, heskes assignment rule.
      * Radius 2.309: error 4.32916
      * Radius 1.221: error 1.11585
      * Radius 0.4902: error 0.807717
      * Radius 0: error 0.535856
      v Final quantisation error: 0.323399.

# fit() reports completed relational coefficients

    Code
      map <- fit(model, reference_typed_data("relational", data), verbose = TRUE)
    Message
      The initial prototypes do not sum to one: they are completed by the centre of mass of the observations.
      i Continuous annealing over 20 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 2.51536
      * Radius 2.107: error 1.75537
      * Radius 1.918: error 1.02972
      * Radius 1.74: error 0.819761
      * Radius 1.572: error 0.704472
      * Radius 1.415: error 0.655339
      * Radius 1.268: error 0.608818
      * Radius 1.129: error 0.568491
      * Radius 0.9994: error 0.528635
      * Radius 0.8774: error 0.490604
      * Radius 0.7628: error 0.457669
      * Radius 0.6552: error 0.432907
      * Radius 0.5541: error 0.411521
      * Radius 0.4593: error 0.393594
      * Radius 0.3702: error 0.379148
      * Radius 0.2865: error 0.367659
      * Radius 0.208: error 0.359542
      * Radius 0.1343: error 0.354351
      * Radius 0.06501: error 0.351375
      * Radius 0: error 0.349731
      v Final quantisation error: 0.345539.

# the k-means reports its iterations

    Code
      km <- fit(model, data$train, verbose = TRUE)
    Message
      i Batch k-means, 6 iterations (stable).
      * Iteration 1: error 8.25776
      * Iteration 2: error 1.83094
      * Iteration 3: error 0.932234
      * Iteration 4: error 0.926391
      * Iteration 5: error 0.924256
      * Iteration 6: error 0.921769
      v Final quantisation error: 0.921769.

---

    Code
      km <- fit(kmodel, reference_typed_data("kernel", data), verbose = TRUE)
    Message
      i Batch k-means, 6 iterations (stable).
      * Iteration 1: error 8.25776
      * Iteration 2: error 1.83094
      * Iteration 3: error 0.932234
      * Iteration 4: error 0.926391
      * Iteration 5: error 0.924256
      * Iteration 6: error 0.921769
      v Final quantisation error: 0.921769.

# the k-means warns when the partition is not stable

    Code
      km <- fit(model, data$train)
    Condition
      Warning in `fit()`:
      The clustering did not reach a stable partition
      i It still changed after 1 iteration: increase `max_iter` in the `som_batch()` algorithm of `kmeans_model()`.

---

    Code
      km <- suppressWarnings(fit(model, data$train, verbose = TRUE))
    Message
      i Batch k-means, 1 iteration (not stable).
      * Iteration 1: error 8.25776
      v Final quantisation error: 1.83094.

# som_tune() reports the best configuration

    Code
      tune <- som_tune(model, data$train, max_radius = c(2, 3), verbose = TRUE)
    Message
      v Best of 2 fits: fit 1, with quantisation_error 0.202467.

# fit() reports the radii left before a stable partition

    Code
      map <- fit(model, data$train, verbose = TRUE)
    Message
      i Stepwise annealing over 4 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 1.12614 after 2 epochs (not stable)
      * Radius 1.221: error 0.526589 after 2 epochs (not stable)
      * Radius 0.4902: error 0.350591 after 2 epochs (not stable)
      * Radius 0: error 0.259957 after 2 epochs (not stable)
      v Final quantisation error: 0.259957.

# the training report shows the oscillations

    Code
      report_training(trace, model)
    Message
      i Stepwise annealing over 2 radii, gaussian (normalised) neighbourhood, single assignment rule.
      * Radius 2.309: error 2 after 3 epochs (oscillating)
      * Radius 0: error 1.5 after 2 epochs (stable)
      v Final quantisation error: 1.5.

