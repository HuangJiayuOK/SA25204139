#include <Rcpp.h>
#include <cmath>
#include <random>

using namespace Rcpp;

//' @title Calculate Log-Posterior (Internal)
//' @description Calculates the log-posterior density for the genetic linkage example.
//' @param theta The parameter to estimate.
//' @param counts A numeric vector of observed counts.
//' @return The log-likelihood value.
//' @export
// [[Rcpp::export]]
double log_posterior(double theta, NumericVector counts) {
   if (theta < 0 || theta > 1) return R_NegInf;
   
   // Calculate log-likelihood
   double log_lik = 
     counts[0] * log(0.5 + theta/4.0) +
     counts[1] * log((1.0 - theta)/4.0) +
     counts[2] * log((1.0 - theta)/4.0) +
     counts[3] * log(theta/4.0);
   
   return log_lik; // Using Uniform(0,1) prior, so prior term is constant 0
 }

//' @title Metropolis-Hastings Sampler for Genetic Linkage
//' @description A Metropolis-Hastings sampler implementation using Rcpp for Exercise 11.8.
//' @param n_samples Number of samples to generate (default 10000).
//' @param start Initial value for theta (default 0.5).
//' @param proposal_sd Standard deviation for the normal proposal distribution (default 0.1).
//' @param burnin Number of burn-in iterations (default 2000).
//' @param seed Random seed for reproducibility (default 123).
//' @return A numeric vector of posterior samples with an "acceptance_rate" attribute.
//' @examples
//' \dontrun{
//' samples <- mh_sampler_cpp(n_samples = 1000, seed = 123)
//' mean(samples)
//' }
//' @export
// [[Rcpp::export]]
NumericVector mh_sampler_cpp(int n_samples = 10000, 
                              double start = 0.5,
                              double proposal_sd = 0.1,
                              int burnin = 2000,
                              int seed = 123) {
   
   // Fixed observed data (genetic linkage counts)
   NumericVector counts = NumericVector::create(125, 18, 20, 34);
   
   // Set up random number generators
   std::mt19937 gen(seed);
   std::uniform_real_distribution<> unif(0.0, 1.0);
   std::normal_distribution<> norm(0.0, proposal_sd);
   
   // Initialization
   NumericVector samples(n_samples);
   double current = start;
   double current_log_post = log_posterior(current, counts);
   int accept_count = 0;
   
   // Main Metropolis-Hastings loop
   for (int i = 0; i < (n_samples + burnin); ++i) {
     // 1. Propose new value
     double candidate = current + norm(gen);
     
     // 2. Reflective boundary handling (ensure theta in [0,1])
     if (candidate < 0.0) candidate = -candidate;
     else if (candidate > 1.0) candidate = 2.0 - candidate;
     
     // 3. Calculate acceptance probability
     double candidate_log_post = log_posterior(candidate, counts);
     double log_alpha = candidate_log_post - current_log_post;
     
     // 4. Decide to accept or reject
     if (log(unif(gen)) < log_alpha) {
       current = candidate;
       current_log_post = candidate_log_post;
       if (i >= burnin) accept_count++;
     }
     
     // 5. Save sample (after burn-in period)
     if (i >= burnin) {
       samples[i - burnin] = current;
     }
   }
   
   // Add acceptance rate as an attribute
   samples.attr("acceptance_rate") = (double)accept_count / n_samples;
   return samples;
 }