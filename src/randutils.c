#include "randutils.h"

double randgamma(double rr) {
  double bb, cc, dd;
  double uu, vv, ww, xx, yy, zz;

  if ( rr <= 0.01) {
    /* Not well defined, set to zero or value and skip. */
    if (rr<=0.0) {
      return 0.0;
    } else {
      return rr;
    }
  } else if ( rr == 1.0 ) {
    /* Exponential */
    return - log(unif_rand());
  } else if ( rr < 1.0 ) {
    /* Use Johnks generator */
    cc = 1.0 / rr;
    dd = 1.0 / (1.0-rr);
    while (1) {
      xx = pow(unif_rand(), cc);
      yy = xx + pow(unif_rand(), dd);
      if ( yy <= 1.0 ) {

        if((-log(unif_rand()) * xx / yy) == 0){
          rdebug3(1,"\n  xx %f: yy: %f cc: %f",xx,yy,cc);
        }

        return -log(unif_rand()) * xx / yy;
      }
    }
  } else { /* rr > 1.0 */
    /* Use bests algorithm */
    bb = rr - 1.0;
    cc = 3.0 * rr - 0.75;
    while (1) {
      uu = unif_rand();
      vv = unif_rand();
      ww = uu * (1.0 - uu);
      yy = sqrt(cc / ww) * (uu - 0.5);
      xx = bb + yy;
      if (xx >= 0) {
        zz = 64.0 * ww * ww * ww * vv * vv;
        if ( ( zz <= (1.0 - 2.0 * yy * yy / xx) ) ||
             ( log(zz) <= 2.0 * (bb * log(xx / bb) - yy) ) ) {
          return xx;
        }
      }
    }
  }
}

/* A gamma random number with shape rr and scale 1, for every rr > 0.
 *
 * randgamma() returns rr itself when rr <= 0.01, which is the mean of the
 * distribution and not a draw from it.  For those shapes this function uses
 * the fact that if X is gamma with shape rr+1 and U is uniform on (0,1)
 * then X * U^(1/rr) is gamma with shape rr.  The result is 0.0 when the
 * value is too small for a double, which happens often for small rr. */
double randgamma_exact(double rr) {
  if ( rr <= 0.0 ) return 0.0;
  if ( rr > 0.01 ) return randgamma(rr);
  return randgamma(rr + 1.0) * pow(unif_rand(), 1.0 / rr);
}

int randnumtable(double alpha, int numdata) {
  /* The number of tables is 1 plus the sum, over ii = 1 .. numdata-1, of
   * independent Bernoulli draws with success probability alpha/(ii+alpha).
   *
   * Drawing each of them takes numdata-1 uniform random numbers.  Instead,
   * the indices are split into blocks [lo, hi).  Within a block every success
   * probability is at most pmax = alpha/(lo+alpha).  Each index is made a
   * "candidate" independently with probability pmax, by jumping from one
   * candidate to the next with a geometric random number, and a candidate ii
   * is counted with probability (lo+alpha)/(ii+alpha).  An index is then
   * counted with probability pmax * (lo+alpha)/(ii+alpha) = alpha/(ii+alpha),
   * independently of the others, as required.  The expected number of random
   * numbers is of order alpha * log(numdata).
   *
   * The result has the same distribution as the loop over all indices, but
   * uses the random numbers differently, so for a given seed the value
   * differs.  Blocks with pmax > 0.25 use the loop over all indices, because
   * jumping saves little there. */
  int numtable;
  double ii, lo, hi, nd, pmax, lq;

  if ( numdata == 0 ) return 0;
  numtable = 1;
  if ( alpha <= 0.0 ) return numtable;
  nd = (double) numdata;
  lo = 1.0;
  while ( lo < nd ) {
    hi = 2.0 * lo;
    if ( hi < 32.0 ) hi = 32.0;
    if ( hi > nd ) hi = nd;
    pmax = alpha / (lo + alpha);
    if ( pmax > 0.25 ) {
      for ( ii = lo ; ii < hi ; ii += 1.0 ) {
        if ( unif_rand() < alpha / (ii + alpha) ) numtable++;
      }
    } else {
      lq = log1p(-pmax);
      ii = lo;
      while (1) {
        /* number of non-candidates before the next candidate */
        ii += floor(log(unif_rand()) / lq);
        if ( ii >= hi ) break;
        if ( unif_rand() * (ii + alpha) < (lo + alpha) ) numtable++;
        ii += 1.0;
      }
    }
    lo = hi;
  }
  return numtable;
}

void randdir(double *pi, double *alpha, int veclength, int skip) {
  double *pi2, *piend;
  double sum;

  sum = 0.0;
  piend = pi + veclength*skip;
  for ( pi2 = pi ; pi2 < piend ; pi2 += skip) {
    sum += *pi2 = randgamma(*alpha);
    alpha += skip;
  }
  for ( pi2 = pi ; pi2 < piend ; pi2 += skip) {
    *pi2 /= sum;
  }
}

double randbeta(double aa, double bb) {
  aa = randgamma(aa);
  bb = randgamma(bb);
  return aa/(aa+bb);
}

int randmult(double *pi, int veclength, int skip) {
  double *pi2, *piend;
  double sum = 0.0, mass;
  int cc = 0;

  piend = pi + veclength*skip;
  for ( pi2 = pi ; pi2 < piend ; pi2 += skip )
    sum += *pi2;
  mass = unif_rand() * sum;
  while (1) {
    mass -= *pi;
    if ( mass <= 0.0 ) break;
    pi += skip;
    cc ++;
  }
  return cc;
}

int randuniform(int numvalue) {
  return floor(unif_rand() * numvalue);
}

double randconparam(double alpha, int numgroup, int *numdata, int *numtable,
                    double alphaa, double alphab, int numiter) {
  int iter, jj, nd, zz;
  double aa, bb, xx;
  for ( iter = 0 ; iter < numiter ; iter++ ) {
    aa = alphaa;
    bb = alphab;
    for ( jj = 0 ; jj < numgroup ; jj++ ) {
      nd = numdata[jj];
      xx = randbeta(alpha+1.0, nd);
      zz = ( unif_rand() * (alpha + nd) < nd );

      aa += numtable[jj] - zz;
      bb -= log(xx);
    }
    alpha = randgamma(aa) / bb;
  }
  return alpha;
}
