library(shiny)

set.seed(2026)
truth <- c(65, 6, 4)
x <- seq(0, 2, length.out = 32)
y <- truth[1] + truth[2] * x + rnorm(length(x), sd = truth[3])
X <- cbind(1, x)
ols <- lm(y ~ x)
mle <- c(unname(coef(ols)), sqrt(mean(residuals(ols)^2)))
initial <- c(60, 0, log(8))
parameter <- c("Intercept (mm)", "Slope (mm per 100 m)", "Error SD (mm)")
joint_limits <- list(c(45, 85), c(-12, 24), c(0, 22))
nest_histogram_min <- 30L

prior_spec <- function(level) {
  switch(level, "Weakly informative" = c(30, 20, 2, 25),
         "Informative" = c(3, 2, 8, 112),
         "Diffuse (proper)" = c(100, 100, 0.5, 0.5))
}

# The chain stores log(sigma). Include the Jacobian for sigma^2 = exp(2 log(sigma)).
log_posterior <- function(state, prior) {
  variance <- exp(2 * state[3])
  if (!is.finite(variance) || variance <= 0) return(-Inf)
  sum(dnorm(y, drop(X %*% state[1:2]), sqrt(variance), log = TRUE)) +
    sum(dnorm(state[1:2], c(65, 4), prior[1:2], log = TRUE)) +
    dgamma(1 / variance, prior[3], rate = prior[4], log = TRUE) - log(variance)
}

gibbs <- function(state, prior) {
  variance <- exp(2 * state[3])
  for (j in 1:2) {
    other <- 3 - j
    conditional_precision <- sum(X[, j]^2) / variance + 1 / prior[j]^2
    conditional_mean <- (sum(X[, j] * (y - X[, other] * state[other])) / variance +
      c(65, 4)[j] / prior[j]^2) / conditional_precision
    state[j] <- rnorm(1, conditional_mean, sqrt(1 / conditional_precision))
  }
  residual <- y - drop(X %*% state[1:2])
  state[3] <- -0.5 * log(rgamma(1, prior[3] + length(y) / 2,
                               rate = prior[4] + sum(residual^2) / 2))
  state
}

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { background:#f3f7f4; color:#183b32; }
    .container-fluid { max-width:1370px; }
    .intro { background:#194d41; color:white; padding:24px; border-radius:14px; margin:18px 0; }
    .panel-card { background:white; padding:15px; border-radius:12px; margin:12px 0; }
    .btn { margin:3px 3px 3px 0; }
  "))),
  div(class = "intro", h1("Exploring MCMC for Bayesian inference"),
      p("Compare Gibbs sampling and Metropolis–Hastings using lizard body length and nest occupancy.")),
  sidebarLayout(
    sidebarPanel(
      conditionalPanel("input.lesson === 'intro'",
        h3("Explore the examples"),
        p("Start with nest occupancy to compare sampler draws with an exact posterior. Then try the lizard regression to explore three parameters together.")),
      conditionalPanel("input.lesson === 'regression'",
      selectInput("sampler", "Sampler", c("Metropolis–Hastings", "Gibbs")),
      selectInput("prior", "Prior for intercept, slope and error SD",
                  c("Weakly informative", "Diffuse (proper)", "Informative")),
      conditionalPanel("input.sampler != 'Gibbs'",
        sliderInput("proposal", "Metropolis–Hastings proposal scale", 0.1, 4, 1, 0.1)),
      actionButton("step", "Next iteration"),
      numericInput("batch", "Iterations per batch", 250, min = 1, max = 5000, step = 1),
      actionButton("run", "Run batch", class = "btn-primary"),
      actionButton("reset", "Reset chain"),
      sliderInput("path_length", "Recent chain states to connect", 1, 30, 12),
      checkboxInput("burn", "Omit the first 100 iterations from marginals", FALSE),
      tags$hr(), textOutput("status"), textOutput("prior_text"),
      p("Changing sampler or prior starts a fresh chain. Each Gibbs iteration updates all three parameters from their full conditional distributions.")),
      conditionalPanel("input.lesson === 'nests'",
        h3("Nest survey and sampler"),
        numericInput("nest_n", "Number of nests", 20, min = 1, max = 500, step = 1),
        sliderInput("nest_truth", "True occupancy probability", 0, 1, 0.4, 0.01),
        actionButton("nest_draw", "Draw a new sample"),
        tags$hr(),
        radioButtons("nest_sampler", "Nest sampler", c("Metropolis–Hastings", "Gibbs")),
        conditionalPanel("input.nest_sampler !== 'Gibbs'",
          sliderInput("nest_proposal_sd", "Proposal step SD", 0.01, 0.50, 0.15, 0.01),
          textOutput("nest_proposal_rule"),
          p("Changing the step SD restarts the nest chain on the same sample."),
          textOutput("nest_acceptance")
        ),
        actionButton("nest_step", "Next nest iteration"),
        actionButton("nest_batch", "Run 250 nest iterations"),
        actionButton("nest_reset", "Reset nest example")
      )
    ),
    mainPanel(
      tabsetPanel(id = "lesson", selected = "intro",
        tabPanel("Bayesian inference", value = "intro",
          div(class = "panel-card",
            h2("From likelihood to posterior"),
            p("In the frequentist analyses used in this course, unknown parameters were treated as fixed, and uncertainty was described through repeated sampling. Bayesian inference uses a probability distribution to express uncertainty about the parameters, conditional on the observed data and the model."),
            p(HTML("<strong>Bayes’ rule:</strong> p(θ | y) = p(y | θ) p(θ) / p(y)")),
            tags$ul(
              tags$li(strong("Prior p(θ). "), "Uncertainty about the parameters θ before using these data."),
              tags$li(strong("Likelihood p(y | θ). "), "How the probability or density of the observed data y varies with θ. This is the same likelihood used in maximum-likelihood estimation."),
              tags$li(strong("Posterior p(θ | y). "), "Updated uncertainty about θ after combining the prior and likelihood.")
            ),
            p("The denominator p(y) is the integral of the likelihood times the prior over all parameter values. It makes the posterior integrate to one. In the nest example we can calculate the posterior exactly. In more complex models, MCMC draws can approximate posterior summaries without evaluating this integral."),
            h3("Why use Bayesian inference?"),
            tags$ul(
              tags$li("Incorporate relevant information from earlier studies or ecological knowledge through the prior, and check how conclusions change under other plausible priors."),
              tags$li("Answer questions directly, such as the posterior probability that a size difference exceeds an ecologically meaningful value."),
              tags$li("Carry parameter uncertainty into predictions by averaging predictions over posterior draws.")
            ),
            p("These conclusions depend on the data, likelihood and prior. Checking those assumptions and the behaviour of the sampler is part of the analysis."),
            h3("Further reading"),
            tags$ul(
              tags$li(tags$a("Ellison (2004). Bayesian inference in ecology. Ecology Letters, 7, 509–520.",
                             href = "https://doi.org/10.1111/j.1461-0248.2004.00603.x",
                             target = "_blank", rel = "noopener noreferrer")),
              tags$li(tags$a("Banner, Irvine and Rodhouse (2020). The use of Bayesian priors in Ecology: The good, the bad and the not great. Methods in Ecology and Evolution, 11, 882–889.",
                             href = "https://doi.org/10.1111/2041-210X.13407",
                             target = "_blank", rel = "noopener noreferrer"))
            )
          )),
        tabPanel("Occupancy: 1 parameter", value = "nests",
          div(class = "panel-card", h3("One parameter: probability a nest is occupied"),
            textOutput("nest_data_summary"),
            plotOutput("nest_plot", height = "430px"),
            textOutput("nest_histogram_status"),
            h4("Reading the right plot"),
            p("The right plot shows prior × likelihood. Metropolis–Hastings divides its value at the proposal by its value at the current state to get r. For this symmetric proposal, the acceptance probability is α = min(1, r). A proposal with half the current target height has acceptance probability 0.5. Proposals outside (0, 1) have target height zero."),
            p("At the proposed probability, the black cross shows the uniform draw multiplied by the target height at the previous state. A cross below the target curve means accept. The proposal dot is green if accepted and red if rejected."),
            uiOutput("nest_status"),
            tags$hr(),
            h4("What the two samplers are doing"),
            p("With just one parameter, a Gibbs update draws directly from the posterior and keeps every draw. In the regression, each Gibbs update conditions on the current values of the other parameters."),
            p("Metropolis–Hastings uses the ratio of the unnormalised targets. The posterior normalising constant cancels from that ratio."),
            p("The left plot shows the exact Beta posterior as a reference. It is fixed once the sample and prior are set. The histogram approximates it as draws accumulate and can be rough early in the chain."),
            tags$details(open = "open",
              tags$summary("Derive the exact posterior"),
              p("Let p be the occupancy probability, n the number of nests sampled, and k the number occupied. The formulas below apply for 0 < p < 1."),
              tags$ul(
                tags$li(strong("Prior. "), HTML("Beta(2, 2) gives density π(p) = 6p(1 − p).")),
                tags$li(strong("Likelihood. "), HTML("L(p; k, n) = choose(n, k) p<sup>k</sup>(1 − p)<sup>n−k</sup>.")),
                tags$li(strong("Multiply prior and likelihood. "),
                        HTML("The product is proportional to p<sup>k+1</sup>(1 − p)<sup>n−k+1</sup>. The factors 6 and choose(n, k) are constant in p.")),
                tags$li(strong("Posterior. "),
                        HTML("Divide by the Beta function B(k + 2, n − k + 2) to get the density p<sup>k+1</sup>(1 − p)<sup>n−k+1</sup> / B(k + 2, n − k + 2). This is Beta(k + 2, n − k + 2)."))
              ),
              textOutput("nest_posterior_example")
            )
          )),
        tabPanel("Regression: 3 parameters", value = "regression",
          div(class = "panel-card", h3("Joint views"),
            p("Red circles mark proposals, green dots mark accepted proposals, and the blue line connects recent chain states. The blue ring marks the current state. Rejection repeats the previous state. Plot limits stay fixed, so extreme proposals can fall outside the view."),
            plotOutput("joint", height = "315px")),
          div(class = "panel-card", h3("Prior and accumulating posterior draws"),
            p("Simulation truth: intercept 65 mm at sea level, slope +6 mm per 100 m, and error SD 4 mm."),
            p("Solid blue marks the maximum-likelihood estimate from the observed data. Dashed green marks the posterior mean estimated from the retained draws. Dotted grey marks the simulation truth."),
            p("The posterior is fixed by the data and prior. Its histogram changes as draws accumulate. Repeated states after rejection count toward the histogram. Curves show the prior over the displayed range."),
            plotOutput("marginal", height = "325px")),
          div(class = "panel-card", h3("Data and model"),
            p("Elevation is measured in 100 m units above sea level. The intercept is expected length at 0 m and the slope is the expected change per 100 m."),
            p("The observations are modelled as normal with mean intercept + slope × elevation in 100 m units and constant error SD."),
            p("The simulator used an intercept of 65 mm, a slope of +6 mm per 100 m, and an error SD of 4 mm."),
            plotOutput("data", height = "350px"),
            p("Metropolis–Hastings proposes a joint normal random walk on intercept, slope and log(error SD). Gibbs uses a normal conditional for each regression coefficient and an inverse-gamma conditional for the error variance. The diffuse option uses broad, proper priors.")
          ))
      )
    )
  )
)

server <- function(input, output, session) {
  empty_chain <- function() data.frame(intercept = numeric(), slope = numeric(), sd = numeric())
  fresh <- function() list(current = initial, proposals = empty_chain(),
                           draws = empty_chain(), accepted = logical())
  chain <- reactiveVal(fresh())
  observeEvent(list(input$sampler, input$prior, input$reset), chain(fresh()), ignoreInit = TRUE)

  advance <- function(n) {
    current_chain <- chain()
    n <- min(n, 20000L - nrow(current_chain$draws))
    if (n <= 0) return(invisible(NULL))
    prior <- prior_spec(input$prior)
    current <- current_chain$current
    proposed <- sampled <- matrix(NA_real_, n, 3)
    accepted <- logical(n)
    for (i in seq_len(n)) {
      if (input$sampler == "Gibbs") {
        candidate <- gibbs(current, prior)
        accepted[i] <- TRUE
      } else {
        candidate <- current + rnorm(3, sd = input$proposal * c(0.9, 1.4, 0.15))
        accepted[i] <- log(runif(1)) < log_posterior(candidate, prior) - log_posterior(current, prior)
      }
      if (accepted[i]) current <- candidate
      proposed[i, ] <- c(candidate[1:2], exp(candidate[3]))
      sampled[i, ] <- c(current[1:2], exp(current[3]))
    }
    colnames(proposed) <- colnames(sampled) <- names(current_chain$draws)
    chain(list(current = current, proposals = rbind(current_chain$proposals, as.data.frame(proposed)),
               draws = rbind(current_chain$draws, as.data.frame(sampled)),
               accepted = c(current_chain$accepted, accepted)))
  }
  observeEvent(input$step, advance(1L))
  observeEvent(input$run, {
    req(is.finite(input$batch), input$batch >= 1, input$batch <= 5000)
    advance(as.integer(input$batch))
  })

  output$status <- renderText({
    s <- chain()
    n <- nrow(s$draws)
    paste(sprintf("Iteration %s of 20,000. Current state: intercept %.2f, slope %.2f, error SD %.2f.",
                  n, s$current[1], s$current[2], exp(s$current[3])),
          if (n && input$sampler != "Gibbs") sprintf("Latest proposal %s. Overall acceptance %.1f%%.",
                  if (tail(s$accepted, 1)) "accepted" else "rejected", 100 * mean(s$accepted)) else "")
  })
  output$prior_text <- renderText({
    p <- prior_spec(input$prior)
    sprintf("Independent priors: intercept Normal(65, SD %g), slope Normal(4, SD %g), variance inverse-gamma(shape %g, scale %g).",
            p[1], p[2], p[3], p[4])
  })
  output$joint <- renderPlot({
    s <- chain()
    current <- c(s$current[1:2], exp(s$current[3]))
    par(mfrow = c(1, 3), mar = c(4, 4, 1, 0.8))
    for (pair in list(c(1, 2), c(1, 3), c(2, 3))) {
      i <- pair[1]
      j <- pair[2]
      px <- s$proposals[[i]]
      py <- s$proposals[[j]]
      plot(current[i], current[j], type = "n", xlab = parameter[i], ylab = parameter[j],
           xlim = joint_limits[[i]], ylim = joint_limits[[j]])
      points(px, py, col = adjustcolor("#b62636", 0.55), pch = 1)
      points(px[s$accepted], py[s$accepted], col = adjustcolor("#168050", 0.7), pch = 16, cex = 0.7)
      recent <- tail(s$draws, input$path_length)
      lines(recent[[i]], recent[[j]], col = "#164fa0", lwd = 2)
      points(current[i], current[j], col = "#164fa0", pch = 1, cex = 1.8, lwd = 2)
    }
  })
  output$marginal <- renderPlot({
    s <- chain()
    p <- prior_spec(input$prior)
    d <- s$draws
    if (isTRUE(input$burn)) d <- d[seq_len(nrow(d)) > 100, , drop = FALSE]
    par(mfrow = c(1, 3), mar = c(4, 4, 2, 0.8))
    for (j in 1:3) {
      values <- d[[j]]
      limits <- joint_limits[[j]]
      grid <- seq(max(limits[1], if (j == 3) 0.01 else -Inf), limits[2], length.out = 300)
      density <- if (j < 3) dnorm(grid, c(65, 4)[j], p[j]) else
        dgamma(1 / grid^2, p[3], rate = p[4]) * 2 / grid^3
      breaks <- seq(limits[1], limits[2], length.out = 26)
      bin_id <- cut(values, breaks, include.lowest = TRUE, labels = FALSE)
      heights <- if (length(values)) tabulate(bin_id, nbins = 25) / (length(values) * diff(breaks)) else rep(0, 25)
      plot(grid, density, type = "n", xlim = limits, ylim = c(0, max(density, heights)),
           xlab = parameter[j], ylab = "Density", main = paste(nrow(d), "draws"))
      rect(head(breaks, -1), 0, tail(breaks, -1), heights, col = "#a9d8bd", border = "white")
      lines(grid, density, col = "#4d3580", lwd = 2)
      abline(v = truth[j], col = "grey35", lty = 3, lwd = 2)
      abline(v = mle[j], col = "#164fa0", lwd = 2)
      if (length(values)) abline(v = mean(values), col = "#168050", lty = 2, lwd = 2)
      legend("topright", c("Prior", "Posterior draws"), col = c("#4d3580", "#a9d8bd"),
             lty = c(1, 1), lwd = c(2, 5), bty = "n", cex = 0.8)
    }
  })
  output$data <- renderPlot({
    plot(100 * x, y, pch = 19, col = "#168050", xlab = "Elevation (m)", ylab = "Lizard length (mm)")
    lines(100 * x, fitted(ols), lwd = 2)
  })

  nest_sample <- reactiveVal(list(n = 20L, occupied = 7L, truth = 0.4))
  posterior <- reactive({
    d <- nest_sample()
    c(2 + d$occupied, 2 + d$n - d$occupied)
  })
  fresh_nest <- function() list(iteration = 0L, current = 0.55, draws = numeric(),
                                accepted_count = 0L, alpha_sum = 0, distance_sum = 0)
  nest <- reactiveVal(fresh_nest())
  observeEvent(input$nest_draw, {
    req(is.finite(input$nest_n), input$nest_n >= 1, input$nest_n <= 500,
        input$nest_n == floor(input$nest_n))
    nest_sample(list(n = input$nest_n, occupied = rbinom(1, input$nest_n, input$nest_truth),
                     truth = input$nest_truth))
    nest(fresh_nest())
  })
  output$nest_data_summary <- renderText({
    d <- nest_sample()
    shape <- posterior()
    sprintf("Current sample: %d occupied out of %d nests, with true probability of a nest being occupied being %.2f. The likelihood peaks at %.3f. The Beta(2, 2) prior gives a Beta(%d, %d) posterior with mean %.3f. Draw a new sample to apply changes to the sampling controls.",
            d$occupied, d$n, d$truth, d$occupied / d$n, shape[1], shape[2], shape[1] / sum(shape))
  })
  output$nest_posterior_example <- renderText({
    d <- nest_sample()
    sprintf("For the current sample, k = %d and n − k = %d, giving Beta(%d + 2, %d + 2) = Beta(%d, %d).",
            d$occupied, d$n - d$occupied, d$occupied, d$n - d$occupied,
            d$occupied + 2, d$n - d$occupied + 2)
  })
  observeEvent(list(input$nest_sampler, input$nest_reset), {
    nest(fresh_nest())
  }, ignoreInit = TRUE)
  observeEvent(input$nest_proposal_sd, {
    if (input$nest_sampler != "Gibbs") nest(fresh_nest())
  }, ignoreInit = TRUE)
  output$nest_proposal_rule <- renderText({
    sprintf("Proposal = current value + Normal step (mean 0, SD %.2f). About 68%% of steps lie within ±%.2f before any rejection.",
            input$nest_proposal_sd, input$nest_proposal_sd)
  })
  output$nest_acceptance <- renderText({
    s <- nest()
    if (!s$iteration) return("Run iterations to track acceptance and movement.")
    sprintf("Over %d iterations: mean acceptance probability %.3f, moves accepted %.1f%% (%d of %d), mean distance moved %.4f per iteration including rejections.",
            s$iteration, s$alpha_sum / s$iteration, 100 * s$accepted_count / s$iteration,
            s$accepted_count, s$iteration, s$distance_sum / s$iteration)
  })
  advance_nest <- function(n) {
    previous <- nest()
    gibbs_mode <- input$nest_sampler == "Gibbs"
    shape <- posterior()
    d <- nest_sample()
    log_kernel <- function(p) {
      if (p <= 0 || p >= 1) return(-Inf)
      dbeta(p, 2, 2, log = TRUE) + dbinom(d$occupied, d$n, p, log = TRUE)
    }
    current <- previous$current
    draws <- numeric(n)
    accepted_count <- previous$accepted_count
    alpha_sum <- previous$alpha_sum
    distance_sum <- previous$distance_sum
    for (i in seq_len(n)) {
      start <- current
      proposal <- if (gibbs_mode) rbeta(1, shape[1], shape[2]) else rnorm(1, start, input$nest_proposal_sd)
      log_current <- log_kernel(start)
      log_proposal <- log_kernel(proposal)
      ratio <- if (gibbs_mode) NA_real_ else exp(log_proposal - log_current)
      alpha <- if (gibbs_mode) 1 else min(1, ratio)
      u <- if (gibbs_mode) NA_real_ else runif(1)
      accepted <- gibbs_mode || u < alpha
      if (accepted) current <- proposal
      accepted_count <- accepted_count + as.integer(accepted)
      alpha_sum <- alpha_sum + alpha
      distance_sum <- distance_sum + abs(current - start)
      draws[i] <- current
    }
    nest(list(iteration = previous$iteration + n, previous = start,
              current = current, proposal = proposal, current_kernel = exp(log_current),
              proposal_kernel = exp(log_proposal), ratio = ratio,
              alpha = alpha, u = u, accepted = accepted, draws = c(previous$draws, draws),
              accepted_count = accepted_count, alpha_sum = alpha_sum, distance_sum = distance_sum))
  }
  observeEvent(input$nest_step, advance_nest(1L))
  observeEvent(input$nest_batch, advance_nest(250L))
  output$nest_histogram_status <- renderText({
    n <- length(nest()$draws)
    if (n < nest_histogram_min) {
      return(sprintf("Draws appear as ticks along the bottom. The histogram appears after %d draws. Repeated states share a tick.",
                     nest_histogram_min))
    }
    sprintf("The left histogram contains %d chain states, including repeats after rejection. Bars above the fixed density axis are clipped.",
            n)
  })
  output$nest_status <- renderUI({
    s <- nest()
    if (!s$iteration) return(p("Click Next nest iteration to begin at occupancy probability 0.55."))
    if (is.na(s$u)) return(p(sprintf("Iteration %d. Gibbs drew %.3f directly from the posterior.",
                                     s$iteration, s$current)))
    tagList(
      h4(sprintf("Iteration %d", s$iteration)),
      p(sprintf("Current before the proposal: %.4f. Proposed probability: %.4f.",
                s$previous, s$proposal)),
      tags$ol(
        tags$li(sprintf("Ratio r = (prior × likelihood at proposal) / (prior × likelihood at current value) = %.6g / %.6g = %.6g. The exact posterior curve is a visual reference.",
                        s$proposal_kernel, s$current_kernel, s$ratio)),
        tags$li(sprintf("Acceptance probability α = min(1, r) = min(1, %.6g) = %.6g.",
                        s$ratio, s$alpha)),
        tags$li(sprintf("Uniform(0, 1) draw u = %.6g. Compare u with α = %.6g. %s. The chain is now at %.4f.",
                        s$u, s$alpha,
                        if (s$accepted) "Accepted because u < α" else "Rejected because u ≥ α",
                        s$current)),
        tags$li(p(sprintf("Equivalent to step 3. In the right plot, the cross height is u × the previous target = %.6g × %.6g = %.6g. The target height at the proposal is %.6g. Accept if the cross is below the target. Otherwise reject. Both checks give the same decision.",
                          s$u, s$current_kernel, s$u * s$current_kernel, s$proposal_kernel)),
                if (s$proposal <= 0 || s$proposal >= 1)
                  p("This proposal lies outside (0, 1), where the target is zero."))
      )
    )
  })
  output$nest_plot <- renderPlot({
    s <- nest()
    d <- nest_sample()
    shape <- posterior()
    grid <- seq(0, 1, length.out = 1001)
    posterior_density <- function(p) dbeta(p, shape[1], shape[2])
    mle_p <- d$occupied / d$n
    posterior_peak <- posterior_density((shape[1] - 1) / (sum(shape) - 2))
    likelihood <- dbinom(d$occupied, d$n, grid) /
      dbinom(d$occupied, d$n, mle_p) * posterior_peak
    par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    bins <- if (length(s$draws) >= nest_histogram_min) {
      hist(s$draws, breaks = seq(0, 1, length.out = 26), plot = FALSE)
    } else NULL
    density_limit <- 1.55 * max(1.5, posterior_peak)
    plot(grid, posterior_density(grid), type = "n",
         ylim = c(0, density_limit), yaxs = "i",
         xlab = "Occupancy probability", ylab = "Density",
         main = sprintf("Exact posterior and %d draws", length(s$draws)))
    if (!is.null(bins)) {
      rect(head(bins$breaks, -1), 0, tail(bins$breaks, -1), pmin(bins$density, density_limit),
           col = "#93cdb0", border = "#426b58")
      if (any(bins$density > density_limit)) {
        mtext("Histogram exceeds axis limit", side = 3, line = 0.1, cex = 0.7)
      }
    } else if (length(s$draws)) {
      rug(s$draws, ticksize = 0.024, col = "#426b58", lwd = 2)
    }
    lines(grid, posterior_density(grid), lwd = 2, col = "#183b32")
    lines(grid, likelihood, col = "#875700", lty = 5, lwd = 2)
    lines(grid, dbeta(grid, 2, 2), col = "#4d3580", lty = 2, lwd = 2)
    if (length(s$draws)) abline(v = mean(s$draws), col = "#ad4e00", lty = 4, lwd = 2)
    # Stagger the markers so coincident estimates remain distinguishable.
    y_limits <- par("usr")[3:4]
    points(c(mle_p, shape[1] / sum(shape), d$truth),
           y_limits[1] + c(0.045, 0.075, 0.105) * diff(y_limits),
           col = c("#164fa0", "#168050", "grey35"), pch = c(16, 17, 18), cex = 1.15)
    legend("topleft", c("Maximum likelihood", "Exact posterior mean",
                        "Simulation truth", "Mean of accumulated draws"),
           col = c("#164fa0", "#168050", "grey35", "#ad4e00"),
           pch = c(16, 17, 18, NA), lty = c(NA, NA, NA, 4),
           title = "Reference values", bg = "white", cex = 0.75)
    legend("topright", c("Exact posterior", "Prior", "Likelihood (rescaled)",
                         if (is.null(bins)) "Draw ticks" else "Draw histogram"),
           col = c("#183b32", "#4d3580", "#875700", if (is.null(bins)) "#426b58" else "#93cdb0"),
           lty = c(1, 2, 5, NA),
           pch = c(NA, NA, NA, if (is.null(bins)) "|" else 15), bg = "white", cex = 0.75)

    target <- function(p) dbeta(p, 2, 2) * dbinom(d$occupied, d$n, p)
    plot(grid, target(grid), type = "l", lwd = 2, col = "#183b32",
         xlim = range(0, 1, s$proposal),
         ylim = c(0, 1.55 * max(target(grid))),
         xlab = "Occupancy probability", ylab = "Prior × likelihood",
         main = "Unnormalised target")
    if (s$iteration && !is.na(s$u)) {
      previous_density <- target(s$previous)
      points(s$previous, previous_density, pch = 1, cex = 1.4)
        proposed_density <- s$proposal_kernel
        draw_height <- s$u * previous_density
        abline(v = s$proposal, lty = 3, col = "grey65")
        points(s$proposal, proposed_density, pch = 16,
               col = if (s$accepted) "#168050" else "#b62636", cex = 1.4)
    } else if (s$iteration > 0) {
      points(s$current, target(s$current), pch = 16, col = "#168050", cex = 1.4)
    }
    if (input$nest_sampler == "Gibbs") {
      legend("topright", "Current state", col = "#168050", pch = 16, bg = "white", cex = 0.8)
    } else {
      legend("topright", c("Previous state", "Uniform draw × previous target",
                           "Accepted proposal", "Rejected proposal"),
             col = c("black", "black", "#168050", "#b62636"), pch = c(1, 4, 16, 16),
             bg = "white", cex = 0.75)
      if (s$iteration && !is.na(s$u)) {
        points(s$proposal, draw_height, pch = 4, col = "white", cex = 2, lwd = 5)
        points(s$proposal, draw_height, pch = 4, col = "black", cex = 2, lwd = 2)
      }
    }
  })
}

shinyApp(ui, server)
