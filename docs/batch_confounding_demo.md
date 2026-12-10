# Synthetic batch-confounding demonstration

Run the example from the repository root:

```bash
python -m benchmarks.batch_confounding_demo
```

It creates two deterministic, fully synthetic 160-sample designs using seed
1729. Both use the same simulated response effect (0.8 abundance units),
batch-only effect (1.5 units), and normally distributed noise. In the balanced
design, both response groups occur equally in both batches. In the confounded
design, all non-responders are in batch A and all responders are in batch B.
The script prints the overlap diagnostic, mean differences and unadjusted
Welch p-values as JSON.

This is a didactic limitation check, not a performance claim or a model for a
real study. When batch and response are perfectly aligned, a marginal group
contrast cannot identify which factor produced the observed difference. The
reported p-value and confidence interval do not adjust for batch, and the
overlap warning does not repair the design. For real data, investigate the
design with a statistician and use a method appropriate to the study structure
and estimand; no universal adjustment is supplied by this example. Never
interpret the synthetic outputs as clinical evidence.
