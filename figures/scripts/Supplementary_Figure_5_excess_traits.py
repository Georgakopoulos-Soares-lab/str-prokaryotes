# Supplementary Figure 5: traits and the STR excess
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_3_excess_traits'))
# S2 trait effects on STR excess
fig=plt.figure(figsize=(nf.W*.72,105*nf.MM)); c_=fig.add_axes([.27,.1,.7,.81]); order=['Genome size']+list(TRT.values()); sdA=EV2[(EV2.layer=='All')].drop_duplicates('trait').set_index('trait').sd; y0=len(order)-1-np.arange(len(order)); off={'Finished':.27,'Isolate draft':.09,'MAG':-.09,'All':-.27}
for l in off:
    e=EV2[(EV2.outcome=='y_oe')&(EV2.layer==l)].set_index('trait').reindex(order); k=(sdA.reindex(order)/e.sd).values; sig=((e.q<.05)|((e.index=='Genome size')&(e.p<.05))).values; ok=e.beta.notna().values; nf.forest(c_,2**(e.beta*k).values[ok],2**((e.beta-1.96*e.se)*k).values[ok],2**((e.beta+1.96*e.se)*k).values[ok],(y0+off[l])[ok],LSH[l][1],LSH[l][2],sig[ok],ms=2.8,lw=.7)
bands(c_,len(order)); one(c_); c_.legend([Line2D([],[],marker=LSH[l][2],color=LSH[l][1],lw=.7,ms=3) for l in off],[LSH[l][0] for l in off],loc='lower left',bbox_to_anchor=(-.3,1.0),ncols=4); c_.set_yticks(y0,order); c_.tick_params(axis='y',length=0); c_.set_ylim(-.6,len(order)-.4); nf.logt(c_,'x',[.94,.96,.98,1,1.02,1.04,1.06]); c_.set_xlim(.92,1.075); c_.set_xlabel('Fold change in STR excess (observed / expected), per SD or for presence')
finish(fig,'Supplementary_Figure_5_excess_traits')
