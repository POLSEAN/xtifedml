#' @title Data generating process for partially linear panel regression models with
#' interactive fixed effects
#'
#' @description
#'  Generates data from a partially linear regression model for panel data with fixed effects
#'  from Binzhi et al. (2026).
#'
#'  The data generating process is defined as
#'
#' \eqn{Y_{it} = \theta D_{it} + l_0(X_{it}) + \lambda_i'f_t + U_{it},}
#' \eqn{D_{it} = m_0(X_{it}) + \lambda_{i}'f_{t} + V_{it},}
#'
#' where \eqn{U_{it} \sim \mathcal{N}(0,1)}, \eqn{V_{it}  \sim \mathcal{N}(0,1)},
#' \eqn{\lambda_i\sim \mathcal{N}(0,2)}, \eqn{f_t\sim \mathcal{N}(0,2)}.
#'
#' The covariates are distributed as \eqn{X_{it,p} \sim \mathcal{N}(1, 5) + \lambda_i'f_t},
#' where \eqn{p} is the number of covariates.
#'
#' The nuisance functions are generated as follows. For `dgp = "linear"`,
#'
#' \eqn{m_0(X_{it}) = a_1 X_{it,1} + a_2 X_{it,3},}
#'
#' \eqn{g_0(X_{it}) = b_1 X_{it,1} + b_2 X_{it,3} .}
#'
#' For `dgp = "smooth"`,
#'
#' \eqn{m_0(X_{it}) = a_1 max\{X_{it,1},0\} + a_2 |X_{it,3}|,}
#'
#' \eqn{g_0(X_{it}) = b_1 [X_{it,1} \times 1\{X_{it,3}>0\}] + b_2 [X_{it,3} \times X_{it,3}>0),}
#'
#' For `dgp = "discouNTinuous"`,
#'
#' \eqn{m_0(X_{it}) = a_1 [X_{it,1} \times 1(X_{it,1}>0)] + a_2 [X_{it,1} \times X_{it,3}],}
#'
#' \eqn{g_0(X_{it}) = b_1 [X_{it,1} \times X_{it,3}] + b_2 [X_{it,3} \times 1(X_{it,3}>0)].}
#'
#' where \eqn{a_1=b_2=0.25} and \eqn{a_2=b_1=0.5}.
#'
#' @param n_obs (`integer(1)`) \cr
#' The number of subjects (cross-sectional units) to simulate. Default 500.
#'
#' @param t_per (`integer(1)`) \cr
#' The number of time periods to simulate. Default 10.
#'
#' @param dim_x (`integer(1)`) \cr
#' The number of covariates. Default 20.
#'
#' @param theta (`numeric(1)`) \cr
#' The value of the causal parameter. Default 1.
#'
#' @param r (`numeric(1)`) \cr
#' Number of factors. Default 2.
#'
#' @param rho (`numeric(1)`) \cr
#' Parameter governing the correlation between the IFE and the included variables. Default 0.6.
#'
#' @param dgp (`character(1)`) \cr
#' The type of dataset to generate. Default `NULL`.
#'
#' @return A data object.
#'
#' @examples
#' df = make_plpr_data(n_obs = 500, t_per = 10, dim_x = 20, theta = 1, r=2, dgp = "discontinuous")
#'
#' @export
make_plpr_data = function(n_obs = 500, t_per = 10,
                          dim_x = 20, theta = 1, r = 2,
                          rho = 0.6, dgp = NULL){
  assert_count(n_obs)
  assert_count(dim_x)
  assert_numeric(theta, len = 1)

  if (is.null(dgp)){
    stop(print("Specify a panel approach among (`linear`, `smooth`, `discontinuous`)."))
  } else{
    valid_dgp = c("linear", "smooth", "discontinuous")
    assert_choice(dgp, valid_dgp)
  }

  a_1 = 0.25
  a_2 = 0.5
  b_1 = 0.5
  b_2 = 0.25

  time = rep(1:t_per, times=n_obs, each=1)
  id   = rep(1:n_obs, times=1, each=t_per)
  NT = n_obs * t_per
  p = dim_x
  df = data.frame(id, time)

  # Factors
  factor = matrix(rnorm(t_per * r, 0, 1), t_per, r)

  # Loadings
  Gamma = array(rnorm(n_obs * dim_x * r), dim = c(n_obs, dim_x, r)) # For X
  phi    = matrix(rnorm(n_obs * r), n_obs, r)                       # For D only
  lambda = matrix(rnorm(n_obs * r), n_obs, r)                       # For Y only

  active_indices = c(1, 2)

  # Idiosyncratic
  idio = matrix(rnorm(NT * dim_x), NT, dim_x)
  X_common = matrix(0, NT, dim_x)
  ife_active_gamma = numeric(NT)

  for(j in 1:dim_x){
    gamma_j = matrix(rnorm(n_obs * r, 0, 3), n_obs, r)
    comp_j = rowSums(gamma_j[id, ] * factor[time, ])
    X_common[, j] = comp_j
    if(j %in% active_indices){
      ife_active_gamma = ife_active_gamma + comp_j
    }
  }
  X = idio + X_common

  # m0, g0 only depend on ν = idio[, 1:2]
  v1 = idio[, 1]; v2 = idio[, 2]
  if(dgp == "linear"){
    m0   =  a_1 * v1 + a_2 * v2
    g0   =  b_1 * v1 + b_2 * v2
  }else if (dgp == "smooth"){
    m0   =  a_1 * pmax(v1, 0) + a_2 * abs(v2)
    g0   =  b_1 * as.numeric(v1 > 0) + b_2 * log(1 + abs(v2))
  }else if (dgp == "discontinuous"){
    m0   =  a_1 * v1 * as.numeric(v1>0) + a_2 * (v2* v1)
    g0   =  b_1 * (v2 * v1) + b_2 * (v2 * as.numeric(v2>0))
  }

  # IFE components
  ife_d = rowSums(phi[id, ] * factor[time, ])
  ife_y = rowSums(lambda[id, ] * factor[time, ])

  # D and Y
  d = m0 + ife_active_gamma + ife_d + rnorm(NT)
  y = theta * d + g0 +ife_active_gamma + ife_y + rnorm(NT)
  data = data.frame(id, time, y, d, m0, g0, X, factor, ife_y, ife_d)

  return(data)
}
