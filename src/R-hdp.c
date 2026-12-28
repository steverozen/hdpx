/*
 * Structure for hierarchical Dirichlet process mixtures.  Contains a base
 * distribution, concentration parameters, DPs arranged in a tree, and
 * data items for each DP.
 *
 * numdp        The number of DPs.
 * numconparam  The number of concentration parameters.
 * base         The base distribution.
 * conparam     The list of concentration parameters.
 * dp           The list of DPs.  This is arranged in topological order
 *              consistent with the tree structure (first DP is root).
 * dpstate      List of states of DPs.
 * ppindex      List of indices of parents of DPs.  If this is 0 in matlab or
 *              -1 in C, this means the base distribution is the parent.
 * cpindex      List of indices of concentration parameters used by DPs
 * ttindex      List of indices into totalnd/nt arrays used by conparams.
 * clik         Internal use, vector of doubles.
 * ab           Internal use, vector of doubles.  alpha * beta[k] of the
 *              DP that hdp_randdatacc is sampling.
 * ord          Internal use, vector of ints.  The order in which
 *              hdp_randdatacc scans the classes.
 *
 * hdp *rReadHDP(const rArray *mcell)
 *              Reads in a HDP from a matlab struct.
 * void rWriteHDP(rArray *result, HDP *hdp)
 *              Writes a HDP to a matlab struct.  Overwrites fields in
 *              result if necessary.  Frees memory allocated.
 * int hdp_addclass(HDP *hdp)
 *              Adds one new class, increment maxclass if necessary,
 *              returns new number of classes.
 * int hdp_delclass(HDP *hdp,int cc)
 *              Deletes class cc, returns new number of classes.
 * double hdp_likelihood(HDP *hdp)
 *              Calculates log probability of generating observations in
 *              active DPs, given current hidden state configuration.
 * void hdp_randconparam(HDP *hdp,int numiter)
 *              Samples concentration parameters.
 * void hdp_randbeta(HDP *hdp,int jj)
 *              Sample beta (mixing proportions) variables.
 * void hdp_randclassnt(HDP *hdp,int jj)
 *              Sample classnt (number of tables) variables.
 * void hdp_collecttotal(HDP *hdp,int jj)
 *              Sum number of tables and data items per DP.
 * void hdp_dpactivate(HDP *hdp, int jj)
 *              Activates DP jj.  Assumes parent is already activates.
 *              Otherwise crashes.
 * void hdp_dpholdout(HDP *hdp, int jj)
 *              Holds out DP jj.  Assumes parent is activated.
 *              Otherwise crashes.
 * void hdp_iterate(HDP *hdp, double *iterlik, int numiter, int doconparam,
 *     int dolik)
 *              Samples HDP using beta auxiliary variable method for numiter
 *              iterations.  The class assignments are sampled in blocks,
 *              see "Blocked sampling of class assignments" below.
 *              If doconparam>0 then also samples concentration
 *              parameters, for doconparam number of iterations each time.
 *              If dolik is 1 then also calculates and returns the log
 *              probability of data items associated with activated DPs in
 *              iterlik.
 * void hdp_predict(HDP *hdp, double *lik, int numburnin, int numsample,
 *     int numpredict, int *predictjj, int doconparam)
 *              Estimates the log probability of data items in DPs given by
 *              indices in predictjj.  There are numpredict such DPs.  For
 *              each such DP we individually estimate the log probability of
 *              the data items in that DP using the harmonic average
 *              technique of Kass and Raftery 1995, using numburnin number
 *              of burn in iterations, followed by numsample iterations where
 *              we collect the log probabilities.  Returns result in lik,
 *              which in matlab is a numsample x numpredict array of doubles.
 */

#include <Rmath.h> /* lgammafn */
#include "R-hdp.h"


/***************************************************************************/
HDP *rReadHDP(SEXP hdpin) {
  HDP *result;
  result = malloc_and_check(sizeof(HDP));
  rdebug0(1,"Reading HDP.\n");
  result->numdp       = asInteger(rReadListElement(hdpin,"numdp"));
  result->numconparam = asInteger(rReadListElement(hdpin,"numconparam"));
  result->base        = rReadBase(rReadListElement(hdpin,"base"));
  result->dpstate     = rReadIntVector(rReadListElement(hdpin,"dpstate"),result->numdp,0,0);
  result->ppindex     = rReadIntVector(rReadListElement(hdpin,"ppindex"),result->numdp,-1,0);
  result->cpindex     = rReadIntVector(rReadListElement(hdpin,"cpindex"),result->numdp,-1,0);
  result->ttindex     = rReadIntVector(rReadListElement(hdpin,"ttindex"),result->numdp,-1,0);
  result->dp          = rReadDPList(rReadListElement(hdpin,"dp"),
                            result->dpstate,result->base->maxclass);
  result->conparam    = rReadConparamVector(rReadListElement(hdpin,"conparam"));
  result->clik        = malloc_and_check(sizeof(double)*result->base->maxclass);
  result->ab          = malloc_and_check(sizeof(double)*result->base->maxclass);
  result->ord         = malloc_and_check(sizeof(int)*result->base->maxclass);
  return result;
}

void rWriteHDP(SEXP result, HDP *hdp) {
  rdebug0(1,"Writing HDP.\n");
  rWriteDPList(rReadListElement(result,"dp"),hdp->numdp,hdp->dp,hdp->dpstate,hdp->base->numclass+1);
  rWriteConparamVector(rReadListElement(result,"conparam"),hdp->conparam);
  rWriteBase(rReadListElement(result,"base"),hdp->base);
  rWriteListElement(result,"dpstate",rWriteIntVector(hdp->dpstate,hdp->numdp,0));
  /* The functions above freed what they wrote.  Free the rest of what
   * rReadHDP allocated. */
  free(hdp->ppindex);
  free(hdp->cpindex);
  free(hdp->ttindex);
  free(hdp->clik);
  free(hdp->ab);
  free(hdp->ord);
  free(hdp);
}

/***************************************************************************/
#define hdp_extendclass(pointer,start,size,type,zero) { \
  type *pp, *pe; \
  pointer = realloc(pointer, sizeof(type)*size); \
  pp = pointer + start; \
  pe = pointer + size; \
  while ( pp < pe ) { *pp = zero; pp++; } \
}
int hdp_addclass(HDP *hdp) {
  BASE *base;
  DP *alldp, *dp;
  HH hh;
  int numclass, maxclass, numdp, pp, *dpstate, *ppindex;
  double *beta, alpha;

  int jj;
  double bb,b1,b2;

  base     = hdp->base;
  alldp    = hdp->dp;
  numdp    = hdp->numdp;
  numclass = base->numclass;
  maxclass = base->maxclass;
  dpstate  = hdp->dpstate;
  ppindex  = hdp->ppindex;
  rdebug1(1,"addclass %d. ",numclass);

  /* Stick-break beta weights */
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    dp     = alldp + jj;
    if ( dpstate[jj] == ACTIVE ) {
      pp     = ppindex[jj];
      alpha  = dp->alpha;
      if ( pp == -1 ) {
        b1   = randgamma(1.0);
        b2   = randgamma(alpha);
      } else {
        beta = alldp[pp].beta;
        b1   = randgamma(alpha*beta[numclass]);
        b2   = randgamma(alpha*beta[numclass+1]);
      }
      beta   = dp->beta;
      if ((b1+b2)==0){
        beta[numclass] = 0;
        beta[numclass+1] = 0;
      } else {
        bb     = beta[numclass] / (b1 + b2);
        beta[numclass]   = bb * b1;
        beta[numclass+1] = bb * b2;
      }
      rdebug3(3,"\n  jj %d: beta %1.3g %1.3g.",jj,
          beta[numclass],beta[numclass+1]);
    } else {
      rdebug2(3,"\n  jj %d: skipped. state %d",jj,dpstate[jj]);
    }
  }
  rdebug0(3,"\n");
  base->beta[numclass]   = 0.0;
  base->beta[numclass+1] = 1.0;
  base->numclass         = numclass += 1;

  if (numclass+1 >= maxclass) {
    /* increase pool if necessary */
    base->maxclass = maxclass *= 2;
    rdebug1(1,"maxclass %d. ",maxclass);
    numdp = hdp->numdp;
    hh    = base->hh;
    hdp_extendclass(base->classqq,numclass+1,maxclass,QQ,newclass(hh));
    hdp_extendclass(hdp->clik,    numclass+1,maxclass,double,0.0);
    hdp_extendclass(hdp->ab,      numclass+1,maxclass,double,0.0);
    hdp_extendclass(hdp->ord,     numclass+1,maxclass,int,0);
    hdp_extendclass(base->beta,   numclass+1,maxclass,double,0.0);
    for ( jj = 0 ; jj < numdp ; jj++ ) {
      dp    = alldp + jj;
      if ( dpstate[jj] == ACTIVE ) {
        hdp_extendclass(dp->beta,   numclass+1,maxclass,double,0.0);
      }
      if ( dpstate[jj] != HELDOUT ) {
        hdp_extendclass(dp->classnd,numclass+1,maxclass,int,0);
        hdp_extendclass(dp->classnt,numclass+1,maxclass,int,0);
      }
    }
  }
 return numclass;
}


/***************************************************************************/
#define hdp_deleteclass(array,start,size,type) { \
  type *pp, *pe, tmpvar; \
  pp     = array + start; \
  pe     = array + size; \
  tmpvar = *pp; \
  while ( pp < pe ) { *pp = *(pp+1); pp++; } \
  *pe = tmpvar; \
}
int hdp_delclass(HDP *hdp, int cc) {
  BASE *base;
  DP *alldp, *dp;
  int numclass, numdata, numdp, *datacc, *dpstate;

  int ii, jj;

  rdebug1(1,"delclass %d. ",cc);
  base      = hdp->base;
  alldp     = hdp->dp;
  numclass  = base->numclass;
  numdp     = hdp->numdp;
  dpstate   = hdp->dpstate;
  hdp_deleteclass(base->classqq,cc,numclass,QQ);
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    dp      = alldp + jj;
    if ( dpstate[jj] == ACTIVE ) {
      hdp_deleteclass(dp->beta,   cc,numclass,double);
    }
    if ( dpstate[jj] != HELDOUT ) {
      rdebugarray(3,"\n  old classnd","%2d",dp->classnd,numclass+1);
      hdp_deleteclass(dp->classnd,cc,numclass,int);
      rdebugarray(3,"  new classnd","%2d",dp->classnd,numclass+1);
      rdebugarray(3,"  old classnt","%2d",dp->classnt,numclass+1);
      hdp_deleteclass(dp->classnt,cc,numclass,int);
      rdebugarray(3,"  new classnt","%2d",dp->classnt,numclass+1);
      numdata = dp->numdata;
      datacc  = dp->datacc;
      for ( ii = 0 ; ii < numdata ; ii++ )
        datacc[ii] -= ( datacc[ii] > cc );
    }
  }
  base->beta[numclass]       = 0.0;
  base->beta[numclass-1]     = 1.0;
  base->numclass = numclass -= 1;
  return numclass;
}

/***************************************************************************/
/* Log probability of the observations in active DPs, computed one data
 * item at a time.  hdp_likelihood() calls this only when a DP that holds
 * data is not active. */
static double hdp_likelihood_items(HDP *hdp) {
  DP *alldp, *dp;
  SS *datass;
  HH hh;
  QQ *classqq;
  int *datacc, numdp, numdata, *dpstate;

  int ii, jj;
  double lik;

  /* remove all data items from their classes */
  numdp   = hdp->numdp;
  alldp   = hdp->dp;
  dpstate = hdp->dpstate;
  hh      = hdp->base->hh;
  classqq = hdp->base->classqq;
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    dp = alldp + jj;
    if ( dpstate[jj] == ACTIVE ) {
      numdata = dp->numdata;
      datass  = dp->datass;
      datacc  = dp->datacc;
      for ( ii = 0 ; ii < numdata ; ii++ )
        deldata(hh,classqq[datacc[ii]],datass[ii]);
    }
  }
  /* calculate likelihood and add data items back in */
  lik = 0.0;
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    dp = alldp + jj;
    if ( dpstate[jj] == ACTIVE ) {
      numdata = dp->numdata;
      datass  = dp->datass;
      datacc  = dp->datacc;
      for ( ii = 0 ; ii < numdata ; ii++ )
        lik += adddatalik(hh,classqq[datacc[ii]],datass[ii]);
    }
  }
  return lik;
} /* hdp_likelihood_items */

double hdp_likelihood(HDP *hdp) {
  HH hh;
  QQ *classqq, qq;
  int numdp, *dpstate, numclass, numdim;
  int jj, cc, tt;
  double lik, lgeta0;

  rdebug0(1,"likelihood: ");
  numdp   = hdp->numdp;
  dpstate = hdp->dpstate;
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    if ( dpstate[jj] != ACTIVE && hdp->dp[jj].numdata > 0 ) {
      /* classqq may then count data items that are not part of the
       * likelihood, so the counts alone are not enough */
      lik = hdp_likelihood_items(hdp);
      rdebug1(1,"%1.3g. ",lik);
      return lik;
    }
  }
  /* Every DP that holds data is active, so classqq counts exactly the
   * data items in the likelihood.  Adding the items of a class one at a
   * time, as hdp_likelihood_items() does, multiplies predictive
   * probabilities that telescope to a ratio of gamma functions, so the
   * log probability depends only on the counts:
   *   sum over classes cc of
   *     lgamma(eta[0]) - lgamma(eta[0] + qq[0])
   *     + sum over categories tt of
   *         lgamma(eta[tt] + qq[tt]) - lgamma(eta[tt])
   * where qq = classqq[cc].  This takes numclass * numdim steps instead
   * of two passes over all data items.  The result differs from that of
   * hdp_likelihood_items() only by floating point rounding. */
  hh       = hdp->base->hh;
  classqq  = hdp->base->classqq;
  numclass = hdp->base->numclass;
  numdim   = hh.numdim;
  lgeta0   = lgammafn(hh.eta[0]);
  lik      = 0.0;
  for ( cc = 0 ; cc < numclass ; cc++ ) {
    qq = classqq[cc];
    if ( qq[0] == 0 ) continue;
    lik += lgeta0 - lgammafn(hh.eta[0] + qq[0]);
    for ( tt = 1 ; tt <= numdim ; tt++ ) {
      if ( qq[tt] > 0 )
        lik += lgammafn(hh.eta[tt] + qq[tt]) - lgammafn(hh.eta[tt]);
    }
  }
  rdebug1(1,"%1.3g. ",lik);
  return lik;
} /* hdp_likelihood */

/***************************************************************************/
void hdp_randconparam(HDP *hdp, int numiter) {
  DP *alldp, *dp;
  CONPARAM *allconparam, *conparam;
  int numconparam, numdp, *dpstate, *cpindex;

  int cp, jj;

  rdebug0(2,"sample conparam. ");

  /* sample alpha */
  allconparam = hdp->conparam;
  numconparam = hdp->numconparam;
  dpstate     = hdp->dpstate;
  cpindex     = hdp->cpindex;

  rdebug0(3,"\n");
  for ( cp = 0 ; cp < numconparam ; cp++ ) {
    conparam = allconparam + cp;
    rdebug2(3,"  cp %d: oldalpha %1.3g ",cp,conparam->alpha);
    conparam->alpha = randconparam(conparam->alpha,
        conparam->numdp,conparam->totalnd,conparam->totalnt,
        conparam->alphaa,conparam->alphab,numiter);
    rdebug1(3," newalpha %1.3g.\n",conparam->alpha);
  }

  /* update DP's alphas */
  alldp       = hdp->dp;
  numdp       = hdp->numdp;
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    dp = alldp + jj;
    if ( dpstate[jj] == ACTIVE ) {
      cp        = cpindex[jj];
      dp->alpha = allconparam[cp].alpha;
    }
  }
}

/***************************************************************************/
void hdp_randbeta(HDP *hdp, int jj) {
  BASE *base;
  DP *alldp, *dp;
  int *classnd, numclass;
  double alpha, *beta;

  int cc, pp;
  double *clik;

  base     = hdp->base;
  numclass = base->numclass;
  alldp    = hdp->dp;
  dp       = alldp + jj;
  clik     = hdp->clik;

  rdebug0(2,"sample beta. ");
  classnd = dp->classnd;
  alpha   = dp->alpha;
  pp      = hdp->ppindex[jj];
  beta = ( pp == -1 ) ? base->beta : alldp[pp].beta;
  for ( cc = 0 ; cc <= numclass ; cc++ )
    clik[cc] = classnd[cc] + alpha*beta[cc];
  randdir(dp->beta,clik,numclass+1,1);
  rdebugarray(3,"\n  beta","%1.3g",dp->beta,numclass+1);
}

void hdp_randclassnt(HDP *hdp, int jj) {
  DP *alldp, *dp;
  // CONPARAM *conparam;
  int numclass;
  double alpha, *beta;
  int *classnd, *classnt, *pclassnd;

  /* temp variables */
  int cc, pp; // deleted tt, nd, sp, nt because compiler said they were unused

  // conparam = hdp->conparam;
  numclass = hdp->base->numclass;
  // numdp    = hdp->numdp;
  alldp    = hdp->dp;
  dp       = alldp + jj;

  pp       = hdp->ppindex[jj];
  alpha    = dp->alpha;
  classnd  = dp->classnd;
  classnt  = dp->classnt;

  rdebug0(2,"sample classnt. ");
  if ( pp == -1 ) {
    for ( cc = 0 ; cc < numclass ; cc++ ) {
      classnt[cc] = ( classnd[cc] > 0 );
    }
    rdebugarray(3,"\n  new classnt","%d",classnt,numclass+1);
  } else {
    pclassnd = alldp[pp].classnd;
    beta     = alldp[pp].beta;
    for ( cc = 0 ; cc < numclass ; cc++ ) {
      pclassnd[cc] -= classnt[cc];
      pclassnd[cc] += ( classnt[cc] =
                        randnumtable(alpha*beta[cc],classnd[cc]) );
    }
    rdebugarray(3,"  new classnt","%d",classnt,numclass+1);
  }
}

void hdp_collecttotal(HDP *hdp, int jj) {
  DP *dp;
  CONPARAM *conparam;
  int numclass, *classnd, *classnt, cp, tt;
  int cc, nd, nt;

  conparam = hdp->conparam;
  numclass = hdp->base->numclass;
  dp       = hdp->dp + jj;

  cp       = hdp->cpindex[jj];
  tt       = hdp->ttindex[jj];
  classnd  = dp->classnd;
  classnt  = dp->classnt;
  nd = 0;
  nt = 0;

  for ( cc = 0 ; cc < numclass ; cc++ ) {
    nd += classnd[cc];
    nt += classnt[cc];
  }
  conparam[cp].totalnd[tt] = nd;
  conparam[cp].totalnt[tt] = nt;
}

/* Number of data items after which hdp_randdatacc computes the class weights
 * and their sum again in full, to limit the rounding error in the running
 * sum. */
#define HDP_WEIGHT_REFRESH 1024

/* Prepare the scan of the classes of one DP: set ab[kk] = alpha * beta[kk]
 * and put the classes 0 .. numclass in ord[], in order of decreasing classnd.
 * Classes with equal classnd keep their index order, and the empty class
 * numclass has classnd 0, so it is always the last entry of ord[]. */
static void hdp_setscan(double *ab, int *ord, double alpha, const double *beta,
                        const int *classnd, int numclass) {
  int kk, ll, nd;
  for ( kk = 0 ; kk <= numclass ; kk++ ) {
    ab[kk] = alpha * beta[kk];
    nd = classnd[kk];
    for ( ll = kk ; ll > 0 && classnd[ord[ll-1]] < nd ; ll-- )
      ord[ll] = ord[ll-1];
    ord[ll] = kk;
  }
}

/* Samples the class of data items of DP jj, one item at a time.  The items
 * are sel[0], ..., sel[numsel-1], in that order, or the first numsel items
 * in the stored order if sel is NULL. */
static void hdp_randdatacc_items(HDP *hdp, int jj, const int *sel,
                                 int numsel) {
  /* variables to be read in from hdp struct */
  BASE *base;
  DP *alldp, *dp; //deleted unused variable *par
  HH hh;
  QQ *classqq;
  SS *datass, ss;
  int numclass, *datacc, pp; // numdp,
  double alpha, *beta;
  int *classnd; // , *classnt;

  /* temp variables */
  int ii, cc, kk, ll, tt;
  /* class weights, their running sum, and the scan order: see the comment
   * in the loop below */
  double *clik, *ab, eta0, etas, total, wnew, mass;
  int *ord, sincefull;
  SS prevss;

  base        = hdp->base;
  numclass    = base->numclass;
  hh          = base->hh;
  classqq     = base->classqq;
  // numdp       = hdp->numdp;
  alldp       = hdp->dp;
  dp          = alldp + jj;
  clik        = hdp->clik;
  ab          = hdp->ab;
  ord         = hdp->ord;
  eta0        = hh.eta[0];
  etas        = 0.0;
  total       = 0.0;
  sincefull   = 0;
  prevss      = -1; /* not a category, so the first item computes all weights */

  rdebug1(2,"jj %d\n",jj);
  rdebug0(2,"Sample datacc. ");
  pp         = hdp->ppindex[jj];
  datass     = dp->datass;
  datacc     = dp->datacc;
  classnd    = dp->classnd;
  // classnt    = dp->classnt;
  alpha      = dp->alpha;
  beta       = ( pp == -1 ) ? base->beta : alldp[pp].beta;

  if ( numsel > 0 )
    hdp_setscan(ab,ord,alpha,beta,classnd,numclass);

  for ( tt = 0 ; tt < numsel ; tt++ ) {
    ii = ( sel == NULL ) ? tt : sel[tt];
    ss = datass[ii];
    cc = datacc[ii];
    rdebug4(3,"\n  DP %d item %d oldcc %d numclass %d.\n",
        jj,ii,cc,numclass);

    /* sample class assignment for each data item */
    rdebug0(3,"  remove data.\n");
    deldata(hh,classqq[cc],ss);
    rdebugarray(3,"  old classnd","%d",classnd,numclass+1);
    classnd[cc] -= 1;

    /* clik[kk] is the weight of class kk for this item: the marginal
     * likelihood of category ss in class kk (the value that
     * marglikelihoods() computes) times (classnd[kk] + alpha*beta[kk]).
     * total is the sum of the weights.
     *
     * The data items of a DP are stored grouped by category (see
     * hdp_setdata.R).  Between two consecutive items of one category the
     * counts change in at most two classes: the class that the previous
     * item was added to, and the class that this item was just removed
     * from.  So the weights and their sum are computed in full only when
     * the category changes, when a class is added, or after
     * HDP_WEIGHT_REFRESH items.  Otherwise only the weights of those two
     * classes are computed, and total is adjusted by the change.
     *
     * The class is then drawn by scanning the classes in the order ord[],
     * the classes with the most data items of this DP first, so that the
     * scan usually stops after a few classes.  The draw has the same
     * probabilities as randmult(clik,numclass+1,1), apart from rounding in
     * total, but it maps the uniform random number to a class in a
     * different order.  The sampled chain is therefore a different
     * realization of the same Markov chain than the one sampled by scanning
     * the classes in index order. */
    if ( ss != prevss || sincefull >= HDP_WEIGHT_REFRESH ) {
      etas  = hh.eta[ss];
      total = 0.0;
      for ( kk = 0 ; kk <= numclass ; kk++ ) {
        clik[kk] = (etas + classqq[kk][ss]) / (eta0 + classqq[kk][0])
                   * (classnd[kk] + ab[kk]);
        total   += clik[kk];
      }
      prevss    = ss;
      sincefull = 0;
    } else {
      wnew     = (etas + classqq[cc][ss]) / (eta0 + classqq[cc][0])
                 * (classnd[cc] + ab[cc]);
      total   += wnew - clik[cc];
      clik[cc] = wnew;
    }
    sincefull ++;

    rdebugarray(3,"  clik","%1.3g",clik,numclass+1);
    /* If the scan passes all the other classes, the item goes to the last
     * class in ord[], which is the empty class numclass. */
    mass = unif_rand() * total;
    for ( ll = 0 ; ll < numclass ; ll++ ) {
      mass -= clik[ord[ll]];
      if ( mass <= 0.0 ) break;
    }
    datacc[ii] = cc = ord[ll];

    rdebug1(3,"add data. newcc %d. ",cc);
    adddata(hh,classqq[cc],ss);
    classnd[cc] += 1;
    rdebugarray(3,"new classnd","%d",classnd,numclass+1);

    /* increase number of classes if necessary */
    if ( cc == numclass ) {
      numclass = hdp_addclass(hdp);
      classqq  = base->classqq;
      classnd  = dp->classnd;
      // classnt  = dp->classnt;
      beta     = pp == -1 ? base->beta : alldp[pp].beta;
      /* the vectors have a new entry and may have moved: set up the scan
       * again and compute all weights for the next item */
      clik     = hdp->clik;
      ab       = hdp->ab;
      ord      = hdp->ord;
      hdp_setscan(ab,ord,alpha,beta,classnd,numclass);
      prevss   = -1;
    } else {
      /* keep the weight of class cc and the sum current for the next item */
      wnew     = (etas + classqq[cc][ss]) / (eta0 + classqq[cc][0])
                 * (classnd[cc] + ab[cc]);
      total   += wnew - clik[cc];
      clik[cc] = wnew;
    }
  }
}

/***************************************************************************/

/* Samples the class of every data item of DP jj. */
void hdp_randdatacc(HDP *hdp, int jj) {
  hdp_randdatacc_items(hdp,jj,NULL,hdp->dp[jj].numdata);
}

/***************************************************************************/
/* Blocked sampling of class assignments
 *
 * hdp_randdatacc samples the class of one data item at a time, with the
 * class weights of the DP and the category probabilities of the classes
 * integrated out.  Every item then costs a pass over the classes and an
 * update of the counts.  hdp_blocksweep instead draws these two sets of
 * parameters and samples all items of a DP given them:
 *
 *   phi[kk]   ~ Dirichlet(eta + classqq[kk]), the category probabilities of
 *               class kk, drawn once per sweep,
 *   theta     ~ Dirichlet(classnd + alpha * beta), the class weights of the
 *               DP, drawn when the DP is sampled.
 *
 * Given phi and theta the items of the DP are independent, and all items of
 * one category have the same class probabilities, proportional to
 * theta[kk] * phi[kk][ss].  The items of a category are therefore divided
 * over the classes by one multinomial draw.  The cost depends mostly on the
 * number of categories with data, and much less on the number of items.
 * phi and theta are drawn from their conditional distributions given the
 * current state and are discarded after use, so they are auxiliary
 * variables, and the update leaves the same distribution of the class
 * assignments invariant as hdp_randdatacc does.
 *
 * The multinomial draw is over the classes that exist, so it cannot create
 * a class.  For the update to be reversible it must then also not empty a
 * class, because the reverse move would have to create one.  Only a DP that
 * holds all items of a class can empty it.  For such a class one of two
 * rules applies, depending on the number of items that the DP has in it:
 *
 *   at most HDP_EXCL_FREEZE items   These items keep their class, and the
 *                                   other items of the DP cannot join it.
 *   more than HDP_EXCL_FREEZE items The class takes part in the draw.  The
 *                                   draw for the whole DP is rejected, and
 *                                   the DP keeps its assignments, if the
 *                                   draw leaves HDP_EXCL_FREEZE items or
 *                                   fewer in the class.
 *
 * After an accepted draw each class falls under the same rule as before it,
 * so the reverse draw has the same set of possible outcomes.  That makes
 * the draw a Metropolis-Hastings step with acceptance probability 1 for the
 * outcomes that are not rejected.
 *
 * Classes are created and emptied by hdp_randdatacc_thin, which applies the
 * update of hdp_randdatacc to a random subset of the items in every sweep.
 * Each item is in the subset with probability 1/stride.  The R option
 * hdpx.collapsed.stride sets the stride.  Setting the R option hdpx.blocked
 * to FALSE turns the blocked update off.  The sampler is then that of
 * hdp_randdatacc alone.
 *
 * A DP is sampled in blocks only if its data items are sorted by category,
 * as hdp_setdata.R stores them.  The other DPs are sampled by
 * hdp_randdatacc alone. */

/* Categories with at least this many items to assign are divided over the
 * classes by binomial draws.  Smaller ones draw a class for each item. */
#define HDP_BLOCK_BINOM    64
/* See the comment above. */
#define HDP_EXCL_FREEZE    4
/* Stride used when the R option hdpx.collapsed.stride is not set. */
#define HDP_STRIDE_DEFAULT 16

/* What the blocked update of one DP does with a class. */
#define BK_NONE   0  /* has no items: not in the draw */
#define BK_OPEN   1  /* other DPs have items in it: in the draw */
#define BK_FROZEN 2  /* only this DP has items in it, and few: not in the
                      * draw, and its items stay */
#define BK_KEEP   3  /* only this DP has items in it, and many: in the draw,
                      * which is rejected if too few items stay */

typedef struct {
  int numdim;       /* number of categories */
  int numdp;
  int stride;       /* see hdp_randdatacc_thin */
  int blocked;      /* 0 turns hdp_blocksweep off */
  int cap;          /* number of classes that the vectors below have room for */
  int **cellstart;  /* cellstart[jj][ss-1] is the index of the first item of
                     * category ss in DP jj, and cellstart[jj][numdim] is
                     * numdata.  NULL for a DP that is not sampled in
                     * blocks. */
  double *phi;      /* phi[(ss-1)*cap + kk]: probability of category ss in
                     * class kk */
  int *newqq;       /* newqq[kk*(numdim+1) + ss]: the counts of classqq[kk],
                     * built up again during the sweep */
  int *tot;         /* tot[kk]: current number of items in class kk */
  int *kind;        /* kind[kk]: one of the BK_ values */
  /* The classes in the draw for the current DP, in order of decreasing
   * weight */
  int *cls;         /* class index */
  double *gg;       /* weight, theta without normalization */
  double *ww;       /* weight times the probability of the current category */
  int *newnd;       /* number of items that the draw gives to the class */
  int *cnt;         /* cnt[(ss-1)*cap + ll]: the same for category ss alone */
  int *sel;         /* the items that hdp_randdatacc_thin chose, in the order
                     * in which they are sampled */
} BLOCK;

static int hdp_getintoption(const char *name, int deflt, int minimum) {
  SEXP opt;
  int value;
  opt = GetOption1(install(name));
  if ( ( isInteger(opt) || isReal(opt) || isLogical(opt) ) &&
       length(opt) == 1 ) {
    value = asInteger(opt);
    if ( value != NA_INTEGER && value >= minimum ) return value;
  }
  return deflt;
}

static BLOCK *hdp_blocknew(HDP *hdp) {
  BLOCK *blk;
  DP *dp;
  SS *datass;
  int jj, ii, ss, numdim, numdp, numdata, maxdata, sorted, *cs;

  blk            = malloc_and_check(sizeof(BLOCK));
  blk->numdim    = numdim = hdp->base->hh.numdim;
  blk->numdp     = numdp  = hdp->numdp;
  blk->stride    = hdp_getintoption("hdpx.collapsed.stride",
                                    HDP_STRIDE_DEFAULT,1);
  blk->blocked   = hdp_getintoption("hdpx.blocked",1,0);
  blk->cap       = 0;
  blk->phi       = NULL;
  blk->newqq     = NULL;
  blk->tot       = NULL;
  blk->kind      = NULL;
  blk->cls       = NULL;
  blk->gg        = NULL;
  blk->ww        = NULL;
  blk->newnd     = NULL;
  blk->cnt       = NULL;
  blk->cellstart = malloc_and_check(sizeof(int *)*(numdp > 0 ? numdp : 1));
  maxdata        = 1;
  for ( jj = 0 ; jj < numdp ; jj++ ) {
    blk->cellstart[jj] = NULL;
    dp      = hdp->dp + jj;
    numdata = dp->numdata;
    if ( !blk->blocked || hdp->dpstate[jj] != ACTIVE || numdata == 0 )
      continue;
    datass = dp->datass;
    sorted = ( datass[0] >= 1 && datass[numdata-1] <= numdim );
    for ( ii = 1 ; sorted && ii < numdata ; ii++ )
      sorted = ( datass[ii] >= datass[ii-1] );
    if ( !sorted ) continue;
    cs = malloc_and_check(sizeof(int)*(numdim+1));
    ii = 0;
    for ( ss = 1 ; ss <= numdim ; ss++ ) {
      cs[ss-1] = ii;
      while ( ii < numdata && datass[ii] == ss ) ii++;
    }
    cs[numdim] = numdata;
    blk->cellstart[jj] = cs;
    if ( numdata > maxdata ) maxdata = numdata;
  }
  blk->sel = malloc_and_check(sizeof(int)*maxdata);
  return blk;
}

static void hdp_blockfreevectors(BLOCK *blk) {
  free(blk->phi);
  free(blk->newqq);
  free(blk->tot);
  free(blk->kind);
  free(blk->cls);
  free(blk->gg);
  free(blk->ww);
  free(blk->newnd);
  free(blk->cnt);
}

static void hdp_blockfree(BLOCK *blk) {
  int jj;
  hdp_blockfreevectors(blk);
  for ( jj = 0 ; jj < blk->numdp ; jj++ )
    free(blk->cellstart[jj]);
  free(blk->cellstart);
  free(blk->sel);
  free(blk);
}

/* Make room for numclass classes. */
static void hdp_blockfit(BLOCK *blk, int numclass) {
  int cap, numdim;
  if ( numclass <= blk->cap ) return;
  hdp_blockfreevectors(blk);
  numdim     = blk->numdim;
  blk->cap   = cap = 2 * numclass;
  blk->phi   = malloc_and_check(sizeof(double)*cap*numdim);
  blk->newqq = malloc_and_check(sizeof(int)*cap*(numdim+1));
  blk->tot   = malloc_and_check(sizeof(int)*cap);
  blk->kind  = malloc_and_check(sizeof(int)*cap);
  blk->cls   = malloc_and_check(sizeof(int)*cap);
  blk->gg    = malloc_and_check(sizeof(double)*cap);
  blk->ww    = malloc_and_check(sizeof(double)*cap);
  blk->newnd = malloc_and_check(sizeof(int)*cap);
  blk->cnt   = malloc_and_check(sizeof(int)*cap*numdim);
}

/* The blocked update of DP jj.  See the comment at the top of this
 * section. */
static void hdp_blockdp(BLOCK *blk, HDP *hdp, int jj) {
  BASE *base;
  DP *dp;
  SS *datass;
  double alpha, *beta, *phi, *gg, *ww, weight, total, mass, rest, prob;
  int numclass, numdim, numdata, cap, pp;
  int *classnd, *datacc, *cs, *tot, *kind, *cls, *newnd, *newqq, *cnt;
  int kk, ll, ss, ii, lo, hi, nd, numcls, numfree, left, xx;
  int anyfrozen, anykeep, accept;

  base     = hdp->base;
  numclass = base->numclass;
  numdim   = blk->numdim;
  cap      = blk->cap;
  dp       = hdp->dp + jj;
  pp       = hdp->ppindex[jj];
  alpha    = dp->alpha;
  beta     = ( pp == -1 ) ? base->beta : hdp->dp[pp].beta;
  numdata  = dp->numdata;
  datass   = dp->datass;
  datacc   = dp->datacc;
  classnd  = dp->classnd;
  cs       = blk->cellstart[jj];
  tot      = blk->tot;
  kind     = blk->kind;
  cls      = blk->cls;
  gg       = blk->gg;
  ww       = blk->ww;
  newnd    = blk->newnd;
  newqq    = blk->newqq;

  /* Decide what to do with each class, and draw the weight of each class
   * in the draw.  The weights are gamma variables, which are Dirichlet
   * distributed after division by their sum.  The division is left out
   * because only the ratios of the weights matter.  Classes are kept in
   * order of decreasing weight so that the scans below are short. */
  numcls    = 0;
  anyfrozen = 0;
  anykeep   = 0;
  for ( kk = 0 ; kk < numclass ; kk++ ) {
    nd = classnd[kk];
    if ( tot[kk] > nd ) {
      kind[kk] = BK_OPEN;
    } else if ( nd == 0 ) {
      kind[kk] = BK_NONE;
    } else if ( nd <= HDP_EXCL_FREEZE ) {
      kind[kk]  = BK_FROZEN;
      anyfrozen = 1;
    } else {
      kind[kk] = BK_KEEP;
      anykeep  = 1;
    }
    if ( kind[kk] == BK_OPEN || kind[kk] == BK_KEEP ) {
      weight = randgamma_exact(nd + alpha*beta[kk]);
      if ( weight > 0.0 ) {
        for ( ll = numcls ; ll > 0 && gg[ll-1] < weight ; ll-- ) {
          gg[ll]  = gg[ll-1];
          cls[ll] = cls[ll-1];
        }
        gg[ll]  = weight;
        cls[ll] = kk;
        numcls ++;
      }
    }
  }
  for ( ll = 0 ; ll < numcls ; ll++ )
    newnd[ll] = 0;

  /* Draw the new assignments, one category at a time, into cnt.  The
   * state is not changed yet.  If no class is in the draw, every item of
   * the DP is in a BK_FROZEN class and nothing changes. */
  accept = ( numcls > 0 );
  for ( ss = 1 ; accept && ss <= numdim ; ss++ ) {
    lo      = cs[ss-1];
    hi      = cs[ss];
    numfree = hi - lo;
    if ( anyfrozen ) {
      for ( ii = lo ; ii < hi ; ii++ )
        numfree -= ( kind[datacc[ii]] == BK_FROZEN );
    }
    if ( numfree == 0 ) continue;
    phi   = blk->phi + (ss-1)*cap;
    cnt   = blk->cnt + (ss-1)*cap;
    total = 0.0;
    for ( ll = 0 ; ll < numcls ; ll++ ) {
      cnt[ll] = 0;
      total  += ww[ll] = gg[ll] * phi[cls[ll]];
    }
    if ( !( total > 0.0 ) || !R_FINITE(total) ) {
      /* Cannot happen unless the weights underflow or overflow. */
      accept = 0;
      break;
    }
    if ( numfree < HDP_BLOCK_BINOM ) {
      for ( ii = 0 ; ii < numfree ; ii++ ) {
        mass = unif_rand() * total;
        for ( ll = 0 ; ll < numcls-1 ; ll++ ) {
          mass -= ww[ll];
          if ( mass <= 0.0 ) break;
        }
        cnt[ll] ++;
      }
    } else {
      /* A multinomial draw as a sequence of binomial draws: class ll gets
       * each of the items that are left with probability ww[ll] divided by
       * the summed weight of classes ll and later. */
      rest = total;
      left = numfree;
      for ( ll = 0 ; left > 0 ; ll++ ) {
        if ( ll == numcls-1 ) {
          cnt[ll] = left;
          break;
        }
        prob = ww[ll] / rest;
        if ( prob >= 1.0 ) {
          xx = left;
        } else if ( prob > 0.0 ) {
          xx = (int) rbinom((double) left, prob);
        } else {
          xx = 0;
        }
        cnt[ll] = xx;
        left   -= xx;
        rest   -= ww[ll];
        if ( !( rest > 0.0 ) ) {
          /* rounding left no weight for the later classes */
          cnt[ll] += left;
          break;
        }
      }
    }
    for ( ll = 0 ; ll < numcls ; ll++ )
      newnd[ll] += cnt[ll];
  }
  if ( accept && anykeep ) {
    for ( ll = 0 ; ll < numcls ; ll++ ) {
      if ( kind[cls[ll]] == BK_KEEP && newnd[ll] <= HDP_EXCL_FREEZE )
        accept = 0;
    }
  }

  if ( !accept ) {
    /* The DP keeps its assignments.  Count them into newqq. */
    for ( ii = 0 ; ii < numdata ; ii++ )
      newqq[datacc[ii]*(numdim+1) + datass[ii]] ++;
    return;
  }

  /* Accepted: write the new assignments. */
  for ( kk = 0 ; kk < numclass ; kk++ ) {
    if ( kind[kk] == BK_OPEN || kind[kk] == BK_KEEP ) {
      tot[kk]    -= classnd[kk];
      classnd[kk] = 0;
    }
  }
  for ( ll = 0 ; ll < numcls ; ll++ ) {
    kk          = cls[ll];
    classnd[kk] = newnd[ll];
    tot[kk]    += newnd[ll];
  }
  for ( ss = 1 ; ss <= numdim ; ss++ ) {
    lo  = cs[ss-1];
    hi  = cs[ss];
    if ( lo == hi ) continue;
    cnt = blk->cnt + (ss-1)*cap;
    if ( !anyfrozen ) {
      /* The items of one category are interchangeable, so the classes are
       * written in runs.  The counts add up to hi - lo. */
      ii = lo;
      for ( ll = 0 ; ii < hi ; ll++ ) {
        xx = cnt[ll];
        if ( xx == 0 ) continue;
        kk = cls[ll];
        newqq[kk*(numdim+1) + ss] += xx;
        for ( ; xx > 0 ; xx-- )
          datacc[ii++] = kk;
      }
    } else {
      /* The same, leaving the items of BK_FROZEN classes as they are.  cnt
       * was drawn only if the category has other items, and is read only
       * for those. */
      ll = 0;
      for ( ii = lo ; ii < hi ; ii++ ) {
        kk = datacc[ii];
        if ( kind[kk] != BK_FROZEN ) {
          while ( cnt[ll] == 0 ) ll++;
          cnt[ll] --;
          datacc[ii] = kk = cls[ll];
        }
        newqq[kk*(numdim+1) + ss] ++;
      }
    }
  }
}

/* One blocked update of every DP that can be sampled in blocks. */
static void hdp_blocksweep(BLOCK *blk, HDP *hdp) {
  BASE *base;
  DP *dp;
  HH hh;
  QQ *classqq, qq;
  double *phi, sum;
  int numclass, numdim, cap, numdata, *newqq, *tot, *datacc;
  SS *datass;
  int jj, kk, ss, ii;

  base     = hdp->base;
  numclass = base->numclass;
  if ( !blk->blocked || numclass == 0 ) return;
  hdp_blockfit(blk,numclass);
  hh       = base->hh;
  classqq  = base->classqq;
  numdim   = blk->numdim;
  cap      = blk->cap;
  phi      = blk->phi;
  newqq    = blk->newqq;
  tot      = blk->tot;

  rdebug0(2,"blocked update. ");
  /* phi, and the class sizes.  classqq itself is not kept current during
   * the sweep.  The new counts are collected in newqq and copied to
   * classqq at the end. */
  for ( kk = 0 ; kk < numclass ; kk++ ) {
    qq  = classqq[kk];
    sum = 0.0;
    for ( ss = 1 ; ss <= numdim ; ss++ )
      sum += phi[(ss-1)*cap + kk] = randgamma_exact(hh.eta[ss] + qq[ss]);
    if ( sum > 0.0 ) {
      for ( ss = 1 ; ss <= numdim ; ss++ )
        phi[(ss-1)*cap + kk] /= sum;
    }
    tot[kk] = qq[0];
    for ( ss = 0 ; ss <= numdim ; ss++ )
      newqq[kk*(numdim+1) + ss] = 0;
  }

  for ( jj = hdp->numdp-1 ; jj >= 0 ; jj-- ) {
    dp      = hdp->dp + jj;
    numdata = dp->numdata;
    if ( hdp->dpstate[jj] == HELDOUT || numdata == 0 ) continue;
    if ( blk->cellstart[jj] != NULL ) {
      hdp_blockdp(blk,hdp,jj);
    } else {
      /* a DP whose assignments do not change here, but whose items are in
       * classqq */
      datass = dp->datass;
      datacc = dp->datacc;
      for ( ii = 0 ; ii < numdata ; ii++ )
        newqq[datacc[ii]*(numdim+1) + datass[ii]] ++;
    }
  }

  for ( kk = 0 ; kk < numclass ; kk++ ) {
    qq    = classqq[kk];
    qq[0] = tot[kk];
    for ( ss = 1 ; ss <= numdim ; ss++ )
      qq[ss] = newqq[kk*(numdim+1) + ss];
  }
}

/* The update of hdp_randdatacc for a random subset of the items of DP jj.
 *
 * Each category is in the subset with probability 1/stride, independently
 * of the others, and with all of its items.  Whole categories are chosen,
 * and not single items, because hdp_randdatacc_items computes the weights
 * of all classes for the first item of a category and only adjusts them for
 * the items that follow.  The chosen categories are found by jumping from
 * one to the next with a geometric random number.
 *
 * The items of a chosen category are sampled in random order.  The reason
 * is that hdp_blockdp writes the classes of the items of a category in
 * runs, so the position of an item within its category depends on its
 * class, and sampling the items in the stored order would make the order
 * depend on the state.  With a random order the result is the same as if
 * hdp_blockdp had written the classes in random order. */
static void hdp_randdatacc_thin(BLOCK *blk, HDP *hdp, int jj) {
  double pos, lq;
  int numdim, numsel, *sel, *cs, lo, hi, ii, cc, dd, tmp;

  cs = blk->cellstart[jj];
  if ( cs == NULL ) {
    /* not sampled in blocks: every item, in the stored order */
    hdp_randdatacc(hdp,jj);
    return;
  }
  numdim = blk->numdim;
  sel    = blk->sel;
  numsel = 0;
  lq     = ( blk->stride > 1 ) ? log1p(-1.0 / blk->stride) : 0.0;
  /* pos is the index, from 0, of the next chosen category */
  pos    = ( blk->stride > 1 ) ? floor(log(unif_rand()) / lq) : 0.0;
  while ( pos < numdim ) {
    lo = cs[(int) pos];
    hi = cs[(int) pos + 1];
    for ( ii = lo ; ii < hi ; ii++ )
      sel[numsel + ii - lo] = ii;
    for ( cc = hi-lo-1 ; cc > 0 ; cc-- ) {
      dd = (int) ( unif_rand() * (cc+1) );
      if ( dd > cc ) dd = cc;
      tmp            = sel[numsel+cc];
      sel[numsel+cc] = sel[numsel+dd];
      sel[numsel+dd] = tmp;
    }
    numsel += hi - lo;
    pos    += ( blk->stride > 1 ) ? 1.0 + floor(log(unif_rand()) / lq) : 1.0;
  }
  hdp_randdatacc_items(hdp,jj,sel,numsel);
}

void hdp_iterate(HDP *hdp, double *iterlik,
    int numiter, int doconparam, int dolik) {
  BASE *base;
  QQ *classqq;
  BLOCK *blk;
  // DP *alldp;
  int numdp, *dpstate;
  int jj, cc, iter;

  numdp   = hdp->numdp;
  // alldp   = hdp->dp;
  dpstate = hdp->dpstate;
  blk     = hdp_blocknew(hdp);

  for ( iter = 0 ; iter < numiter ; iter++ ) {
    rdebug1(1,"iter %d: ",iter);
    /* Class assignments are sampled twice: first all items of every DP in
     * blocks, without creating or emptying classes, then a random subset
     * of the items one at a time.  See "Blocked sampling of class
     * assignments" above. */
    hdp_blocksweep(blk, hdp);
    for ( jj = numdp-1 ; jj >= 0 ; jj-- ) {
      rdebug2(2,"\n DP %d state %d: ",jj,dpstate[jj]);
      if ( dpstate[jj] == ACTIVE ) {
        hdp_randdatacc_thin(blk, hdp, jj);
        hdp_randclassnt(hdp, jj);
        hdp_collecttotal(hdp, jj);
      }
    }
    rdebug0(2,"\n");
    for ( jj = 0 ; jj < numdp ; jj++ ) {
      if ( dpstate[jj] == ACTIVE ) hdp_randbeta(hdp, jj);
    }

    /* delete empty classes, only after randclassnt, randbeta for consistency */
    base = hdp->base;
    classqq = base->classqq;
    for ( cc = base->numclass-1 ; cc >= 0 ; cc-- ) {
      if ( numitems(classqq[cc]) == 0 ) hdp_delclass(hdp,cc);
    }

    if ( doconparam > 0 ) hdp_randconparam(hdp,doconparam);

    if ( dolik == 1 ) iterlik[iter] = hdp_likelihood(hdp);

    rdebug0(1,"\n");
  } /* iter */
  hdp_blockfree(blk);
}

void hdp_dpactivate(HDP *hdp, int jj) {
  BASE *base;
  CONPARAM *conparam;
  DP *alldp, *dp;
  HH hh;
  QQ *classqq;
  double *beta;
  int numclass, maxclass, pp, cp, *classnd, *classnt, numdata, *datacc,
        *dpstate;
  SS *datass;
  int cc, ii;

  base     = hdp->base;
  maxclass = base->maxclass;
  alldp    = hdp->dp;
  dpstate  = hdp->dpstate;
  dp       = alldp + jj;

  rdebug1(1,"Activating DP %d.\n",jj);
  if ( dpstate[jj] == HELDOUT ) {
    dp->classnd = classnd = malloc_and_check(sizeof(int)*maxclass);
    dp->classnt = classnt = malloc_and_check(sizeof(int)*maxclass);
    for ( cc = 0 ; cc < maxclass ; cc++ ) {
      classnd[cc] = 0;
    }

    numdata  = dp->numdata;
    numclass = base->numclass;
    hh       = base->hh;
    classqq  = base->classqq;
    datass   = dp->datass;
    dp->datacc = datacc = malloc_and_check(sizeof(int)*numdata);
    for ( ii = 0 ; ii < numdata ; ii++ ) {
      datacc[ii] = cc = randuniform(numclass);
      rdebug1(1,"cc %d\n",cc);
      adddata(hh,classqq[cc],datass[ii]);
      classnd[cc] += 1;
    }
    for ( cc = 0 ; cc < maxclass ; cc++ )
      classnt[cc] = classnd[cc];

    pp = hdp->ppindex[jj];
    if ( pp > -1 ) {
      classnd = alldp[pp].classnd;
      for ( cc = 0 ; cc < numclass ; cc++ )
        classnd[cc] += classnt[cc];
      hdp_collecttotal(hdp,pp);
    }
  }

  conparam  = hdp->conparam;
  cp        = hdp->cpindex[jj];
  dp->alpha = conparam[cp].alpha;
  dp->beta  = beta = malloc_and_check(sizeof(double)*maxclass);
  for ( cc = 0 ; cc < maxclass ; cc++ )
    beta[cc] = 0.0;
  hdp_randbeta(hdp,jj);
  hdp_collecttotal(hdp,jj);
  dpstate[jj] = ACTIVE;
}

void hdp_dpholdout(HDP *hdp, int jj) {
  CONPARAM *conparam;
  BASE *base;
  DP *alldp, *dp;
  HH hh;
  QQ *classqq;
  SS *datass;
  int numclass, numdata, pp, cp, tt, *classnt, *pclassnd, *datacc,
        *dpstate, *ppindex; // *classnd,

  int cc, ii;

  rdebug1(1,"Holding out DP %d.\n",jj);
  alldp    = hdp->dp;
  ppindex  = hdp->ppindex;
  dpstate  = hdp->dpstate;

  base     = hdp->base;
  hh       = base->hh;
  classqq  = base->classqq;

  dp       = alldp + jj;
  numdata  = dp->numdata;
  datacc   = dp->datacc;
  datass   = dp->datass;
  for ( ii = 0 ; ii < numdata ; ii++ )
    deldata(hh,classqq[datacc[ii]],datass[ii]);

  numclass = base->numclass;
  pp       = ppindex[jj];
  // classnd  = dp->classnd;
  classnt  = dp->classnt;
  if ( pp > -1 ) {
    pclassnd = alldp[pp].classnd;
    for ( cc = 0 ; cc < numclass ; cc++ ) {
      pclassnd[cc] -= classnt[cc];
    }
    while ( pp > -1 ) {
      hdp_randclassnt(hdp,pp);
      hdp_collecttotal(hdp,pp);
      pp = ppindex[pp];
    }
  }

  conparam = hdp->conparam;
  cp       = hdp->cpindex[jj];
  tt       = hdp->ttindex[jj];
  conparam[cp].totalnd[tt] = 0;
  conparam[cp].totalnt[tt] = 0;

  free(dp->classnd);
  free(dp->classnt);
  if ( dpstate[jj] == ACTIVE )
    free(dp->beta);

  dpstate[jj] = HELDOUT;
}

void hdp_predict(HDP *hdp, double *lik, int numburnin, int numsample,
    int numpredict, int *predictjj, int doconparam) {
  int jj;


  for ( jj = 0 ; jj < numpredict ; jj++ )
    hdp_dpholdout(hdp,predictjj[jj]);
  for ( jj = 0 ; jj < numpredict ; jj++ ) {
    hdp_dpactivate(hdp,predictjj[jj]);
    hdp_iterate(hdp, NULL, numburnin, doconparam, 0);
    hdp_iterate(hdp, lik, numsample, doconparam, 1);
    lik += numsample;
    hdp_dpholdout(hdp,predictjj[jj]);
  }
  for ( jj = 0 ; jj < numpredict ; jj++ )
    hdp_dpactivate(hdp,predictjj[jj]);

}

