#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using C=complex<double>;
extern "C" {
int fftw_init_threads();
void fftw_plan_with_nthreads(int);
void* fftw_plan_dft_r2c_1d(int,double*,C*,unsigned);
void* fftw_plan_dft_c2r_1d(int,C*,double*,unsigned);
void fftw_execute(void*);
}
const int n=989586,B=2000000,L=B/2+1;
const double Q=1.502640259205375;
alignas(64) double h[n],g[B],a[B],D[n],v[B],p[n],u[n],old[n],r[n],z[B],y[B],f[n],tmp[n],wg[B],off[B];
alignas(64) C H[L],T[L],K[L],P[L];
int J[B],m=0;
void *plan,*inv;
void conv(double *in,double *out,bool adj){
 if(adj){
  memset(a,0,sizeof a);
  #pragma omp parallel for
  for(int j=0;j<m;j++) a[J[j]]=in[j];
 }else{
  memcpy(a,in,n*8);memset(a+n,0,(B-n)*sizeof(double));
 }
 fftw_execute(plan);
 #pragma omp parallel for
 for(int i=0;i<L;i++)T[i]*=adj?conj(K[i]):K[i];
 fftw_execute(inv);
 if(adj){
  #pragma omp parallel for
  for(int i=0;i<n;i++)out[i]=a[i]*f[i];
 }else{
  #pragma omp parallel for
  for(int j=0;j<m;j++)out[j]=a[J[j]];
 }
}
double t;
void refresh(bool update){
 for(int i=0;i<n;i++)a[i]=D[i];
 memset(a+n,0,(B-n)*8);
 fftw_execute(plan);
 #pragma omp parallel for
 for(int i=0;i<L;i++){
  C w=exp(C(0.,-2*M_PI*i/B)), e=C(1.,0.)+w;
  C q=H[i]*(1.-w+t*e), x=T[i]*(2.e-12/n/B)*e;
  if(update)K[i]=q+x;
  T[i]*=q+x*0.5;
 }
 fftw_execute(inv);
 for(int j=0;j<m;j++)v[j]=a[J[j]]+off[j];
}

void precondition(double scale){
 // sum of triangular kernels on each positive run of allowed cells 
 double acc=0;
 for(int i=0;i<n;i++){acc+=u[i];tmp[i]=acc;r[i]=u[i];}
 int l=0;
 while(l<n){
   if(!f[l]){l++;continue;}
   int q=l+1;
   while(q<n&&f[q])++q;
   for(int k: {4,16,64,256,1024,4096}){
     if(k>q-l)break;
     double w=scale*pow(k,.36);
     double acc=0,base=l?tmp[l-1]:0;
     for(int i=l;i<q;i++){
         acc+=tmp[min(q-1,i+k-1)]- (i==l?base:tmp[i-1]);
         if(i-l>=k)acc-=tmp[i-1]-(i==l+k?base:tmp[i-k-1]);
         r[i]+=acc*w/k;
     }
   }
   l=q;
 }
}
int main(int argc,char**argv){
 double target=atof(argv[1]);string tag=argv[2];int its=atoi(argv[3]);
 ifstream("heights",ios::binary).read((char*)h,sizeof h);
 ifstream("gaps",ios::binary).read((char*)g,(2*n-1)*8);
 if(argc>=5)ifstream(argv[4],ios::binary).read((char*)D,sizeof D);
 t=sqrt(target*1e-12/Q);
 static double adapt[2*n]; ifstream("roww",ios::binary).read((char*)adapt,sizeof adapt);
 double wt=argc>5?atof(argv[5]):400,reg=argc>6?atof(argv[6]):0;
 for(int i=0;i<n;i++)f[i]=h[i]>1e-4;
 for(int j=1;j<2*n-1;j++){
  double vv=2*target-((1+t)*(1+t)*g[j]+(1-t)*(1-t)*g[j-1])*5e11;
  if(vv>-1.e8){J[m]=j;off[m]=vv;wg[m]=wt>0?(j>=n?wt:1.):min(adapt[j],1000.);m++;}
 }
 fftw_init_threads();fftw_plan_with_nthreads(omp_get_max_threads());
 plan=fftw_plan_dft_r2c_1d(B,a,T,64); inv=fftw_plan_dft_c2r_1d(B,T,a,64);
 memcpy(a,h,sizeof h);memset(a+n,0,(B-n)*sizeof(double));
 fftw_execute(plan);
 for(int i=0;i<L;i++)H[i]=T[i]*(2./n/B);
 double bp=1,st=omp_get_wtime(),best=1e30;
 for(int it=0;it<=its;it++){
  if(it%100==0||it==its)refresh(true);
  double vv=-1e30,ss=0.;int count=0;
  #pragma omp parallel for reduction(+:ss,count) reduction(max:vv)
  for(int j=0;j<m;j++){ y[j]=wg[j]*max(0.,v[j]);ss+=y[j]*max(0.,v[j]);vv=max(vv,v[j]);count+=v[j]>0; }
  if(vv<=0||it%25==0||it==its){
   double ma=0,mn=1e6;
   for(int i=0;i<n;i++)ma=max(ma,abs(D[i])),mn=min(mn,h[i]-abs(t*h[i]+D[i]*1e-12));
   int k=max_element(v,v+m)-v;
   cout<<it<<" t "<<omp_get_wtime()-st<<" rms "<<sqrt(ss/m)<<" max "<<vv<<" count "<<count<<" D "<<ma<<" min "<<mn<<" j "<<J[k]<<endl;
   if(vv<best){best=vv;ofstream(tag+"best.vec",ios::binary).write((char*)D,sizeof D);}
   if(it%250==0||it==its)ofstream(tag+to_string(it)+".vec",ios::binary).write((char*)D,sizeof D);
   if(vv<=.01*target||!(mn>=0))break;
  }
  conv(y,u,true);
  precondition(argc>=8?atof(argv[7]):0.45);
  double bpr=0,be=0,sp=0;
  #pragma omp parallel for reduction(+:bpr,be,sp)
  for(int i=0;i<n;i++){u[i]+=reg*D[i];bpr+=u[i]*r[i];be+=(u[i]-old[i])*r[i];sp+=p[i]*u[i];old[i]=u[i];}
  double beta=max(0.,be/bp);
  if(beta*sp>.90*bpr)beta=0;
  bp=bpr;
  #pragma omp parallel for
  for(int i=0;i<n;i++)p[i]=beta*p[i]-r[i];
  conv(p,z,false);
  double al=0,g0=0,h0=0;
  for(int i=0;i<n;i++)g0+=D[i]*p[i]*reg,h0+=p[i]*p[i]*reg;
  for(int j=0;j<16;j++){
   double gp=g0+al*h0,hp=h0;
   #pragma omp parallel for simd reduction(+:gp,hp)
   for(int i=0;i<m;i++){
    double s=v[i]+al*z[i];
    gp+=wg[i]*max(0.,s)*z[i];hp+=s>0?wg[i]*z[i]*z[i]:0.;
   }
   if(abs(gp)<1.e-7*bpr)break;
   al-=gp/(hp+1.e-100);
   if(!(al>=0&&al<1.e12)){al=0;memset(p,0,sizeof p);break;}
  }
  #pragma omp parallel for
  for(int i=0;i<n;i++)D[i]+=al*p[i];
  #pragma omp parallel for
  for(int j=0;j<m;j++)v[j]+=al*z[j];
 }
}
