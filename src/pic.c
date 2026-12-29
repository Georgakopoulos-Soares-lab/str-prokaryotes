// phylogenetically independent contrasts on a tree with Pagel's lambda; equals GLS with an intercept
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
// nodes in post-order numbering: par[i] > i for all non-root nodes; root = m-1. tip[i] = row in X or -1. bl = branch to parent, h = root-to-tip depth for tips
double pic(int64_t m,const int64_t*par,const double*bl,const double*h,const int64_t*tip,double lam,const double*X,int64_t n,int64_t p,double*C,int64_t*nodeo){
  double*v=calloc(m,8); char*has=calloc(m,1); int64_t*slot=malloc(m*8); double*pool=malloc((n+4)*p*8); int64_t*fr=malloc((n+4)*8); int64_t nf=0,ns=0; double ld=0; int64_t r=0;
  for(int64_t i=0;i<m;i++){ 
    if(tip[i]>=0){ slot[i]=nf?fr[--nf]:ns++; memcpy(pool+slot[i]*p,X+tip[i]*p,p*8); v[i]=0; has[i]=1; }
    if(!has[i]) continue; if(i==m-1){ ld+=log(v[i]>0?v[i]:1e-12); break; }
    double b=lam*bl[i]; if(tip[i]>=0) b+=(1-lam)*h[i]; double vi=v[i]+b; if(vi<1e-9) vi=1e-9; int64_t q=par[i];
    if(!has[q]){ has[q]=1; slot[q]=slot[i]; v[q]=vi; }
    else { double va=v[q],s=va+vi,w=1/sqrt(s),wa=vi/s,wc=va/s; double*a=pool+slot[q]*p,*c=pool+slot[i]*p,*o=C+r*p; for(int64_t j=0;j<p;j++){ o[j]=(a[j]-c[j])*w; a[j]=a[j]*wa+c[j]*wc; } v[q]=va*vi/s; ld+=log(s); if(nodeo) nodeo[r]=q; r++; fr[nf++]=slot[i]; } }
  free(v);free(has);free(slot);free(pool);free(fr); return ld; }
