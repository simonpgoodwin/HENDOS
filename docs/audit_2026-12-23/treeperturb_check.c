/* HENDOS audit, finding 14. Compares treeperturb with a direct sum for a
 * pair placed at random in a clumpy set of 1000 stars. Built and run by
 * check_findings.py (it links the HENDOS sources with main renamed). */
#include "hendos.h"
extern void treealloc(void);
int main(void){
 n=1000; srand48(7); allocarrays(); n=1000; nthreads=1; nleaf=8; nompj=1<<30; eps2=0; theta=0.3; treealloc();
 double seps[]={100,1000,5000};
 for(int q=0;q<3;q++){double s=seps[q]/206264.806;int bad=0,nt=0,refused=0;double worst=0;
 for(int t=0;t<3000;t++){
  for(int i=0;i<n;i++){m[i]=0.4;for(int k=0;k<3;k++){double u=0;for(int z=0;z<6;z++)u+=drand48()-.5;rp[i][k]=u*0.8;vp[i][k]=drand48();}}
  double d[3]={drand48()-.5,drand48()-.5,drand48()-.5};double dn=norm3(d);for(int k=0;k<3;k++)rp[1][k]=rp[0][k]+s*d[k]/dn;
  treebuild();double xc[3],vc[3]={0};for(int k=0;k<3;k++)xc[k]=.5*(rp[0][k]+rp[1][k]);
  int ex[2]={0,1};double s3,tp;treeperturb(xc,vc,.8,2,ex,&s3,&tp);
  double S=0;for(int i=2;i<n;i++){double r[3];for(int k=0;k<3;k++)r[k]=rp[i][k]-xc[k];double D=norm3(r);S+=m[i]/(D*D*D);}
  double g=2*s*s*s/.8;nt++;if(s3>10*S)bad++; if(g*s3>1e-3&&g*S<1e-3)refused++;}
 printf("sep %g AU: tree perturbation >10x direct in %d of %d; wrongly above 1e-3: %d\n",seps[q],bad,nt,refused);}
}
