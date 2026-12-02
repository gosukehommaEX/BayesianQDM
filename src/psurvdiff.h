// Upper tail probability P(S_t - S_c > q) of the difference of two milestone
// survival probabilities for one set of parameters (src/psurvdiff.cpp).
#ifndef BAYESIANQDM_PSURVDIFF_H
#define BAYESIANQDM_PSURVDIFF_H

double psurvdiff_upper_one(double q, double t0, double a_t, double b_t,
                           double a_c, double b_c, double &max_abserr,
                           int &max_ier);

#endif
