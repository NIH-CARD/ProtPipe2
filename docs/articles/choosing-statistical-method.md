# Choosing a statistical method

| Question | Function | Interpretation |
|----|----|----|
| Two independent groups | [`do_t_test_binary()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_t_test_binary.md) | Difference in mean log2 abundance |
| Two groups with moderated variance or covariates | [`do_limma_binary()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_limma_binary.md) | Contrast coefficient |
| More than two groups | [`do_anova()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_anova.md) | Omnibus F-test |
| Monotonic continuous association | [`do_comparison_continuous()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_comparison_continuous.md) | Spearman rho |
| Linear continuous association with optional covariates | [`do_linear_model()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_linear_model.md) | Coefficient per predictor unit |

Choose the model before inspecting significance. Use BH-adjusted
P-values and report effect sizes where meaningful. These interfaces do
not implement general mixed-effects or paired designs. The omnibus test
has no single signed effect. See the statistical tutorials for runnable
examples.
