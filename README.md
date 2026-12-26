# Ecological MCMC explorer

**[Open the live Shiny app](https://tiagoamarques.github.io/EcologicalMCMC/)**

Compare Gibbs sampling and Metropolis–Hastings for a Bayesian linear regression
of simulated lizard body length on elevation. Step through individual iterations
or run batches and compare all three pairwise views and the marginal distributions.

Run locally with `shiny::runApp(".")` from the repository root.

For browser deployment, set **Settings → Pages → Source** to **GitHub Actions**.
The workflow exports the app with Shinylive and publishes it on pushes to `main`.
