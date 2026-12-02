// Upper tail probability P(T_t - T_c > q) of the difference of two
// independent location-scale t variables by numerical integration, for one
// set of parameters (defined in ptdiff_ni.cpp).
#ifndef BAYESIANQDM_PTDIFF_NI_H
#define BAYESIANQDM_PTDIFF_NI_H

double ptdiff_ni_upper_one(double q, double mu_t, double scale_t,
                           double df_t, double mu_c, double scale_c,
                           double df_c, double &max_abserr, int &max_ier);

#endif
