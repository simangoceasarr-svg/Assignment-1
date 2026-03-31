# ============================================================
#  HASTS 416 — Stochastic Processes
#  Tutorial 1 | Full Solutions in R
#  BSc Honours Statistics / BSc Actuarial Science Part IV
#  25 April 2024
# ============================================================
# Install required packages if not already installed:
#   install.packages(c("markovchain", "igraph", "ggplot2"))
# ============================================================

library(markovchain)
library(igraph)
library(ggplot2)

# ============================================================
#  QUESTION A1: 5-State Markov Chain
# ============================================================

# ── Define transition matrix ─────────────────────────────────
P1 <- matrix(c(
  1.0, 0.0, 0.0, 0.0, 0.0,
  0.5, 0.0, 0.0, 0.0, 0.5,
  0.2, 0.0, 0.0, 0.0, 0.8,
  0.0, 0.0, 1.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 1.0, 0.0
), nrow = 5, byrow = TRUE)
rownames(P1) <- colnames(P1) <- as.character(1:5)

mc1 <- new("markovchain",
           transitionMatrix = P1,
           states            = as.character(1:5),
           name              = "A1")

# ── A1(a): Diagram + class analysis ──────────────────────────
plot(mc1, main = "A1: Markov Chain Diagram")

cat("Communicating classes:\n"); print(communicatingClasses(mc1))
cat("Recurrent classes:\n");     print(recurrentClasses(mc1))
cat("Transient states:\n");      print(transientStates(mc1))
cat("Absorbing states:\n");      print(absorbingStates(mc1))

cat("Period of each state:\n")
for (s in states(mc1)) cat(s, "->", period(mc1, s), "\n")

# ── A1(b): Simulate 3 trajectories ───────────────────────────
set.seed(42)
par(mfrow = c(3, 1))
for (k in 1:3) {
  start <- sample(states(mc1), 1)
  traj  <- markovchainSequence(n = 30, markovchain = mc1,
                               t0 = start, include.t0 = TRUE)
  plot(1:length(traj), as.numeric(traj), type = "s",
       xlab = "Step", ylab = "State",
       main = paste("Trajectory", k, "(start:", start, ")"),
       ylim = c(1, 5), col = k + 1, lwd = 2)
}
par(mfrow = c(1, 1))

# ── A1(c): Steady-state probabilities ────────────────────────
cat("\nSteady-state distribution:\n")
print(steadyStates(mc1))
cat("Is ergodic:", is.irreducible(mc1) && period(mc1) == 1, "\n")
# Expected: pi = (1, 0, 0, 0, 0) — State 1 is the unique absorbing state.
# The chain is NOT ergodic (not irreducible).

# ── A1(d): Unconditional probabilities over time ──────────────
n_steps     <- 50
init_states <- list(c(1,0,0,0,0), c(0,1,0,0,0), c(0,0,0,0,1))
titles      <- c("Start = 1", "Start = 2", "Start = 5")

par(mfrow = c(1, 3))
for (idx in 1:3) {
  pi_t <- matrix(0, n_steps + 1, 5)
  pi_t[1, ] <- init_states[[idx]]
  for (t in 2:(n_steps + 1)) pi_t[t, ] <- pi_t[t - 1, ] %*% P1
  matplot(0:n_steps, pi_t, type = "l", lwd = 2, lty = 1,
          xlab = "Step n", ylab = "Probability",
          main = paste("A1(d):", titles[idx]),
          col  = 1:5, ylim = c(0, 1))
  legend("right", legend = paste("State", 1:5),
         col = 1:5, lty = 1, lwd = 2, cex = 0.7)
}
par(mfrow = c(1, 1))

# ============================================================
#  QUESTION A2: 7-State Markov Chain
# ============================================================

# ── Define transition matrix ─────────────────────────────────
P2 <- matrix(c(
  0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,   # State 1 -> 2
  1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,   # State 2 -> 1
  0.0, 0.0, 0.0, 0.3, 0.2, 0.3, 0.2,   # State 3 -> {4,5,6,7} (transient)
  0.0, 0.0, 0.0, 0.3, 0.3, 0.2, 0.2,   # State 4
  0.0, 0.0, 0.0, 0.2, 0.3, 0.3, 0.2,   # State 5 (self-loop via P[5,5]=0.3)
  0.0, 0.0, 0.0, 0.2, 0.2, 0.4, 0.2,   # State 6
  0.0, 0.0, 0.0, 0.2, 0.2, 0.3, 0.3    # State 7
), nrow = 7, byrow = TRUE)
rownames(P2) <- colnames(P2) <- as.character(1:7)

mc2 <- new("markovchain",
           transitionMatrix = P2,
           states            = as.character(1:7),
           name              = "A2")

# ── A2(a): Chain diagram ──────────────────────────────────────
plot(mc2, main = "A2: Markov Chain Diagram")

# ── A2(b): Classification ─────────────────────────────────────
cat("\n--- A2 Classification ---\n")
cat("Communicating classes:\n"); print(communicatingClasses(mc2))
cat("Recurrent classes:\n");     print(recurrentClasses(mc2))
cat("Transient states:\n");      print(transientStates(mc2))
cat("Absorbing states:\n");      print(absorbingStates(mc2))

cat("Period of each state:\n")
for (s in states(mc2)) cat(s, "->", period(mc2, s), "\n")
# Expected:
#   Recurrent class {1,2}: period 2 (deterministic alternation)
#   Recurrent class {4,5,6,7}: period 1 (aperiodic; State 5 self-loop)
#   Transient state: {3}

# ── A2(c): Simulate 2 trajectories ───────────────────────────
set.seed(42)
par(mfrow = c(2, 1))
for (k in 1:2) {
  start <- sample(states(mc2), 1)
  traj  <- markovchainSequence(n = 50, markovchain = mc2,
                               t0 = start, include.t0 = TRUE)
  plot(1:length(traj), as.numeric(traj), type = "s",
       xlab = "Step", ylab = "State",
       main = paste("A2 Trajectory", k, "(start:", start, ")"),
       ylim = c(1, 7), col = k + 1, lwd = 2)
}
par(mfrow = c(1, 1))

# ── A2(d): Limiting probabilities for class {4,5,6,7} ────────
# Extract sub-matrix for the aperiodic recurrent class
sub_states <- c("4", "5", "6", "7")
P2_sub <- P2[sub_states, sub_states]

# Solve pi * P_sub = pi, sum(pi) = 1
# Equivalent to: pi * (P_sub - I) = 0, sum(pi) = 1
n_sub <- nrow(P2_sub)
A     <- t(P2_sub - diag(n_sub))
A[n_sub, ] <- 1                      # replace last equation with normalisation
b     <- c(rep(0, n_sub - 1), 1)
pi_sub <- solve(A, b)
names(pi_sub) <- sub_states

cat("\nLimiting distribution for class {4,5,6,7}:\n")
print(round(pi_sub, 4))
# Expected: pi_4 ≈ 0.2292, pi_5 ≈ 0.2363, pi_6 ≈ 0.2681, pi_7 ≈ 0.2652
# For class {1,2} (period 2): time-averaged limit is pi_1 = pi_2 = 0.5

# ============================================================
#  QUESTION A3: Road Traffic Markov Chain
# ============================================================
# State space: S = {light, heavy, jammed}
# Transitions every 20 minutes
#   1PM–4PM  ->  P_A  (9 transitions)
#   4PM–6PM  ->  P_B  (6 transitions)
#
# NOTE: The original P_A heavy row [0.3, 0.5, 0.3] sums to 1.1 (typo).
#       Corrected row: [0.2, 0.5, 0.3] (sums to 1.0).
# ============================================================

states_traffic <- c("light", "heavy", "jammed")

P_A <- matrix(c(
  0.4, 0.4, 0.2,
  0.2, 0.5, 0.3,    # corrected from [0.3, 0.5, 0.3]
  0.0, 0.1, 0.9
), nrow = 3, byrow = TRUE,
dimnames = list(states_traffic, states_traffic))

P_B <- matrix(c(
  0.1, 0.5, 0.4,
  0.1, 0.3, 0.6,
  0.0, 0.1, 0.9
), nrow = 3, byrow = TRUE,
dimnames = list(states_traffic, states_traffic))

# ── Helper: integer matrix power ─────────────────────────────
mat_pow <- function(M, n) {
  result <- diag(nrow(M))
  for (i in seq_len(n)) result <- result %*% M
  result
}

# ── A3(a): Distribution at 4PM and 6PM ───────────────────────
pi_0   <- c(1, 0, 0)          # light with certainty at 1PM

P_A9   <- mat_pow(P_A, 9)
pi_4pm <- pi_0 %*% P_A9
cat("\nDistribution at 4PM:\n")
print(round(pi_4pm, 6))
# Expected: light = 0.0741, heavy = 0.2091, jammed = 0.7168

P_B6   <- mat_pow(P_B, 6)
pi_6pm <- pi_4pm %*% P_B6
cat("\nDistribution at 6PM:\n")
print(round(pi_6pm, 6))
# Expected: light = 0.0148, heavy = 0.1326, jammed = 0.8526

# ── A3(b): Monte Carlo simulation of 10,000 trajectories ─────
set.seed(42)
n_sim <- 10000

sim_one <- function() {
  state <- "light"
  for (i in 1:9) state <- sample(states_traffic, 1, prob = P_A[state, ])
  for (i in 1:6) state <- sample(states_traffic, 1, prob = P_B[state, ])
  state
}

final_states <- replicate(n_sim, sim_one())
sim_tab      <- table(final_states) / n_sim

cat("\nSimulated distribution at 6PM (n = 10,000):\n")
print(round(sim_tab[states_traffic], 4))

cat("\nAnalytical distribution at 6PM:\n")
cat(sprintf("  light  = %.4f\n  heavy  = %.4f\n  jammed = %.4f\n",
            pi_6pm[1], pi_6pm[2], pi_6pm[3]))

# ── A3 Plots ──────────────────────────────────────────────────
par(mfrow = c(1, 2))

# Plot 1: Analytical vs simulated bar chart
barplot(rbind(as.numeric(pi_6pm), as.numeric(sim_tab[states_traffic])),
        beside  = TRUE,
        col     = c("steelblue", "tomato"),
        names.arg = states_traffic,
        legend  = c("Analytical", "Simulated"),
        main    = "A3(b): Distribution at 6PM",
        ylab    = "Probability")

# Plot 2: Time evolution of distribution from 1PM to 6PM
pi_curr  <- pi_0
dist_mat <- matrix(NA, 16, 3)
dist_mat[1, ] <- pi_curr
for (t in 2:10)  { pi_curr <- pi_curr %*% P_A; dist_mat[t, ] <- pi_curr }
for (t in 11:16) { pi_curr <- pi_curr %*% P_B; dist_mat[t, ] <- pi_curr }

matplot(dist_mat, type = "l", lwd = 2, lty = 1,
        col  = c("green3", "orange", "red"),
        xlab = "Time step  (1 = 1PM,  10 = 4PM,  16 = 6PM)",
        ylab = "Probability",
        main = "A3: Traffic State Distribution Over Time")
abline(v = 10, lty = 2, col = "gray50")
legend("right", legend = states_traffic,
       col = c("green3", "orange", "red"), lty = 1, lwd = 2)

par(mfrow = c(1, 1))

# ============================================================
#  End of solutions
# ============================================================