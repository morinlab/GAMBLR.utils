test_that("focus_events tests only pairs involving the focus, with the same statistics", {
  set.seed(1)
  n = 200
  status = data.frame(
    sample_id = paste0("s", seq_len(n)),
    a = rbinom(n, 1, 0.3),
    b = rbinom(n, 1, 0.3),
    c = rbinom(n, 1, 0.3),
    d = rbinom(n, 1, 0.3))
  meta = data.frame(sample_id = status$sample_id, group = rep(c("x", "y"), length.out = n))

  full = pairwise_event_association(status, meta, exclude = "none")
  focal = pairwise_event_association(status, meta, focus_events = "a", exclude = "none")

  expect_equal(nrow(full), 6)
  expect_equal(nrow(focal), 3)
  expect_true(all(focal$focus == "a"))
  expect_setequal(focal$partner, c("b", "c", "d"))

  shared = merge(full[, c("event_a", "event_b", "p_value", "odds_ratio")],
                 focal[, c("event_a", "event_b", "p_value", "odds_ratio")],
                 by = c("event_a", "event_b"))
  expect_equal(shared$p_value.x, shared$p_value.y)
  expect_equal(shared$odds_ratio.x, shared$odds_ratio.y)

  # q_focus corrects within the focus event's own pairs
  expect_equal(focal$q_focus, p.adjust(focal$p_value, "BH"))

  expect_error(pairwise_event_association(status, meta, focus_events = "zzz",
                                          exclude = "none"),
               "none of focus_events")
})

test_that("confidence intervals bracket the odds ratio for both methods", {
  set.seed(2)
  n = 300
  a = rbinom(n, 1, 0.4)
  status = data.frame(sample_id = paste0("s", seq_len(n)), a = a,
                      b = ifelse(a == 1, rbinom(n, 1, 0.6), rbinom(n, 1, 0.2)),
                      c = rbinom(n, 1, 0.3))
  meta = data.frame(sample_id = status$sample_id,
                    group = rep(c("x", "y"), length.out = n))

  f = pairwise_event_association(status, meta, exclude = "none")
  expect_true(all(c("conf_low", "conf_high") %in% colnames(f)))
  expect_true(all(f$conf_low <= f$odds_ratio & f$odds_ratio <= f$conf_high))

  l = pairwise_event_association(status, meta, exclude = "none",
                                 method = "logistic", covariates = "group")
  finite = is.finite(l$conf_low) & is.finite(l$conf_high)
  expect_true(any(finite))
  expect_true(all(l$conf_low[finite] <= l$odds_ratio[finite] &
                    l$odds_ratio[finite] <= l$conf_high[finite]))
})
