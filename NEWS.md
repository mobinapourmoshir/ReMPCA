# ReMPCA 0.1.0

* First CRAN release. Accompanies Pourmoshir and Maadooliat (2026),
  "Regularized Principal Component Analysis for Multivariate Two-way Hybrid
  Data", Journal of Data Science (in press); `citation("ReMPCA")` returns
  this article.
* New argument `verbose` in `ReMPCA()`; progress messages and progress bars
  can be suppressed.
* Cross-validation folds still use a fixed internal seed, but the user's
  random number generator state is no longer changed.
* Cross-validation no longer fails with "only 0's may be mixed with negative
  subscripts" when the number of folds leaves the last fold empty; fits that
  previously ran are unchanged.
* Plot functions restore the user's graphical parameters on exit;
  `plot.imgClass()` no longer waits for input in non-interactive sessions.
* The `energydata` data set now contains an object named `energydata`
  (previously `appliance_dat`) and is xz-compressed.
