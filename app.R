library(shiny)

set.seed(2026)
x <- seq(-1, 1, length.out = 32)
y <- 65 + 6 * x + rnorm(length(x), sd = 4)
X <- cbind(1, x)
ols <- lm(y ~ x)
initial <- c(60, 0, log(8))
parameter <- c("Intercept (mm)", "Slope (mm per 100 m)", "Error SD (mm)")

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
  div(class = "intro", h1("Watch MCMC sample a regression posterior"),
      p("Estimate lizard body length along an elevation gradient using Gibbs sampling or Metropolis–Hastings.")),
  sidebarLayout(
    sidebarPanel(
      selectInput("sampler", "Sampler", c("Metropolis–Hastings", "Gibbs")),
      selectInput("prior", "Prior for intercept, slope and error SD",
                  c("Weakly informative", "Diffuse (proper)", "Informative")),
      conditionalPanel("input.sampler != 'Gibbs'",
        sliderInput("proposal", "Metropolis–Hastings proposal scale", 0.1, 4, 1, 0.1)),
      actionButton("step", "Next iteration"),
      numericInput("batch", "Iterations per batch", 250, min = 1, max = 5000, step = 1),
      actionButton("run", "Run batch", class = "btn-primary"),
      actionButton("reset", "Reset chain"),
      checkboxInput("burn", "Omit the first 100 iterations from marginals", FALSE),
      tags$hr(), textOutput("status"), textOutput("prior_text"),
      p("Changing sampler or prior starts a fresh chain. Each Gibbs iteration updates all three parameters from their full conditional distributions.")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Sampler and marginals",
          div(class = "panel-card", h3("Joint views"),
            p("Red circles mark past proposals. Green dots mark accepted proposals. The blue ring marks the current chain state. A rejected proposal leaves the chain at its previous state."),
            plotOutput("joint", height = "315px")),
          div(class = "panel-card", h3("Prior and accumulating posterior draws"),
            p("The posterior is fixed by the data and prior. Its histogram changes as draws accumulate. Repeated states after rejection count toward the histogram. Curves show the prior over the displayed range."),
            plotOutput("marginal", height = "325px"))),
        tabPanel("Data and model",
          div(class = "panel-card", h3("Simulated lizard survey"),
            p("The covariate measures elevation in 100 m units relative to 500 m. The intercept is expected length at 500 m and the slope is the expected change per 100 m."),
            p("The observations are modelled as normal with mean intercept + slope × centred elevation and constant error SD."),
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
           xlim = range(current[i] + c(-0.2, 0.2), px),
           ylim = range(current[j] + c(-0.2, 0.2), py))
      points(px, py, col = adjustcolor("#b62636", 0.55), pch = 1)
      points(px[s$accepted], py[s$accepted], col = adjustcolor("#168050", 0.7), pch = 16, cex = 0.7)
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
      limits <- range(values, list(c(55, 75), c(-6, 14), c(0.5, 12))[[j]])
      grid <- seq(limits[1], limits[2], length.out = 300)
      density <- if (j < 3) dnorm(grid, c(65, 4)[j], p[j]) else
        dgamma(1 / grid^2, p[3], rate = p[4]) * 2 / grid^3
      bins <- if (length(values)) hist(values, breaks = seq(limits[1], limits[2], length.out = 26),
                                        plot = FALSE, include.lowest = TRUE) else NULL
      plot(grid, density, type = "n", ylim = c(0, max(density, bins$density)),
           xlab = parameter[j], ylab = "Density", main = paste(nrow(d), "draws"))
      if (!is.null(bins)) plot(bins, freq = FALSE, add = TRUE, col = "#a9d8bd", border = "white")
      lines(grid, density, col = "#4d3580", lwd = 2)
      legend("topright", c("Prior", "Posterior draws"), col = c("#4d3580", "#a9d8bd"),
             lty = c(1, 1), lwd = c(2, 5), bty = "n", cex = 0.8)
    }
  })
  output$data <- renderPlot({
    plot(500 + 100 * x, y, pch = 19, col = "#168050", xlab = "Elevation (m)", ylab = "Lizard length (mm)")
    lines(500 + 100 * x, fitted(ols), lwd = 2)
  })
}

shinyApp(ui, server)
