// Gradient-free optimisation of an R objective with ensmallen.
//
// The objective is an R closure taking a numeric vector and returning one
// number. It is wrapped in a functor that ensmallen can call as an
// "arbitrary" function (Evaluate(x)) and, for CMA-ES, as a "separable"
// function with a single term. The functor records the best point it has
// seen, because stochastic optimizers (SA, SPSA) do not necessarily return
// the best point they visited, and counts evaluations so that a budget can
// stop any optimizer through an ensmallen callback.

#include <RcppEnsmallen.h>
#include <limits>

// [[Rcpp::depends(RcppEnsmallen)]]

namespace {

class RObjective {
public:
  RObjective(Rcpp::Function fn, double failValue) :
    fn(fn), failValue(failValue), nEval(0),
    bestValue(std::numeric_limits<double>::infinity()) {}

  double Evaluate(const arma::mat& x) {
    if (nEval % 20 == 0) Rcpp::checkUserInterrupt();
    ++nEval;
    Rcpp::NumericVector xv(x.begin(), x.end());
    double value = Rcpp::as<double>(fn(xv));
    if (!std::isfinite(value)) value = failValue;
    if (value < bestValue) {
      bestValue = value;
      bestX = x;
    }
    return value;
  }

  // Separable interface, used by CMA-ES: one function, no shuffling.
  double Evaluate(const arma::mat& x, const size_t /* begin */,
                  const size_t /* batchSize */) {
    return Evaluate(x);
  }
  size_t NumFunctions() const { return 1; }
  void Shuffle() {}

  Rcpp::Function fn;
  double failValue;
  size_t nEval;
  double bestValue;
  arma::mat bestX;
};

// Stops an optimizer once the objective has been evaluated maxEval times.
class EvalBudget {
public:
  EvalBudget(const RObjective& f, size_t maxEval) : f(f), maxEval(maxEval) {}

  template<typename OptimizerType, typename FunctionType, typename MatType>
  bool Evaluate(OptimizerType&, FunctionType&, const MatType&, const double) {
    return maxEval > 0 && f.nEval >= maxEval;
  }

  template<typename OptimizerType, typename FunctionType, typename MatType>
  bool StepTaken(OptimizerType&, FunctionType&, MatType&) {
    return maxEval > 0 && f.nEval >= maxEval;
  }

private:
  const RObjective& f;
  size_t maxEval;
};

template<typename T>
T get(const Rcpp::List& control, const char* name, T fallback) {
  if (control.containsElementNamed(name) && !Rf_isNull(control[name]))
    return Rcpp::as<T>(control[name]);
  return fallback;
}

} // namespace

// Internal: run one ensmallen optimizer on an R objective.
//
// @param fn R function of a numeric vector returning a number.
// @param x0 Starting point.
// @param method One of "cmaes", "sa", "de", "cne", "pso", "spsa".
// @param control Named list of optimizer settings; see ?qsp_fit.
// @param lower,upper Box used by PSO to initialise its particles.
// @return A list with the best point, its value and the evaluation count.
// [[Rcpp::export(.ens_optim)]]
Rcpp::List ens_optim(Rcpp::Function fn, arma::vec x0, std::string method,
                     Rcpp::List control, arma::vec lower, arma::vec upper) {
  const double failValue = get<double>(control, "fail_value", 1e100);
  const size_t maxEval = get<int>(control, "max_eval", 0);
  const size_t n = x0.n_elem;

  RObjective f(fn, failValue);
  EvalBudget budget(f, maxEval);
  arma::mat x = x0;

  if (method == "cmaes") {
    ens::CMAES<> opt(get<int>(control, "lambda", 0),
                     ens::EmptyTransformation<>(),
                     1,
                     get<int>(control, "max_iter", 1000),
                     get<double>(control, "tolerance", 1e-12),
                     ens::FullSelection(),
                     get<double>(control, "step_size", 0.5));
    opt.Optimize(f, x, budget);
  } else if (method == "sa") {
    ens::SA<> opt(ens::ExponentialSchedule(get<double>(control, "lambda", 0.001)),
                  get<int>(control, "max_iter", 10000),
                  get<double>(control, "init_temp", 1.0),
                  get<int>(control, "init_moves", 100),
                  get<int>(control, "move_ctrl_sweep", 50),
                  get<double>(control, "tolerance", 1e-8),
                  get<int>(control, "max_tolerance_sweep", 50),
                  get<double>(control, "max_move_coef", 2.0),
                  get<double>(control, "init_move_coef", 0.3),
                  get<double>(control, "gain", 0.3));
    opt.Optimize(f, x, budget);
  } else if (method == "de") {
    ens::DE opt(get<int>(control, "pop_size", std::max<int>(20, 10 * n)),
                get<int>(control, "max_gen", 200),
                get<double>(control, "crossover_rate", 0.9),
                get<double>(control, "differential_weight", 0.8),
                get<double>(control, "tolerance", -1.0));
    opt.Optimize(f, x, budget);
  } else if (method == "cne") {
    ens::CNE opt(get<int>(control, "pop_size", std::max<int>(20, 10 * n)),
                 get<int>(control, "max_gen", 200),
                 get<double>(control, "mutation_prob", 0.1),
                 get<double>(control, "mutation_size", 0.1),
                 get<double>(control, "select_percent", 0.2),
                 get<double>(control, "tolerance", -1.0));
    opt.Optimize(f, x, budget);
  } else if (method == "pso") {
    ens::LBestPSO opt(get<int>(control, "n_particles", 32),
                      arma::mat(lower), arma::mat(upper),
                      get<int>(control, "max_iter", 300),
                      get<int>(control, "horizon", 50),
                      get<double>(control, "tolerance", 1e-10),
                      get<double>(control, "exploitation", 2.05),
                      get<double>(control, "exploration", 2.05));
    opt.Optimize(f, x, budget);
  } else if (method == "spsa") {
    ens::SPSA opt(get<double>(control, "alpha", 0.602),
                  get<double>(control, "gamma", 0.101),
                  get<double>(control, "step_size", 0.16),
                  get<double>(control, "eval_step_size", 0.1),
                  get<int>(control, "max_iter", 2000),
                  get<double>(control, "tolerance", 1e-10));
    opt.Optimize(f, x, budget);
  } else {
    Rcpp::stop("Unknown ensmallen method '%s'.", method);
  }

  if (f.nEval == 0) Rcpp::stop("The optimizer did not evaluate the objective.");

  return Rcpp::List::create(
    Rcpp::Named("par") = Rcpp::NumericVector(f.bestX.begin(), f.bestX.end()),
    Rcpp::Named("value") = f.bestValue,
    Rcpp::Named("n_eval") = static_cast<double>(f.nEval),
    Rcpp::Named("budget_hit") = (maxEval > 0 && f.nEval >= maxEval));
}
