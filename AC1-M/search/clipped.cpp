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
const double Q=1.5026402124150458;
alignas(64) double h[n],g[B],a[B],D[n],v[B],p[n],u[n],old[n],r[n],z[B],y[B],f[n],tmp[n];
alignas(64) C H[L],T[L];
double weights[B];int J[B],m=0;
void *plan,*inv;
void conv(double *in,double *out,bool adj){
 double s=0;
 if(adj){
  memset(a,0,sizeof a);
  #pragma omp parallel for reduction(+:s)
  for(int j=0;j<m;j++) {a[J[j]]=in[j];s+=in[j];}
 }else{
  #pragma omp parallel for reduction(+:s)
  for(int i=0;i<n;i++){a[i]=in[i];s+=in[i];}
  memset(a+n,0,(B-n)*sizeof(double));
 }
 fftw_execute(plan);
 #pragma omp parallel for
 for(int i=0;i<L;i++)T[i]*=adj?conj(H[i]):H[i];
 fftw_execute(inv);
 s*=2*Q/n;
 if(adj){
  #pragma omp parallel for
  for(int i=0;i<n;i++)out[i]=a[i]-s;
 }else{
  #pragma omp parallel for
  for(int j=0;j<m;j++)out[j]=a[J[j]]-s;
 }
}
void refresh(){
 double mass=0.;
 for(int i=0;i<n;++i){mass+=D[i];a[i]=D[i];}
 memset(a+n,0,(B-n)*sizeof(double));
 fftw_execute(plan);
 for(int i=0;i<L;++i)T[i]=T[i]*(H[i]+(T[i]*(2.e-12/n/B)));
 fftw_execute(inv);
 double offset=Q*mass/n*(2.+mass/n*1e-12);
 for(int j=0;j<m;++j)v[j]=a[J[j]]-offset-g[J[j]]*1e12;
}
void pre(){
 const int K[]={1,5,23,101,457,1559,4096};
 const double W[]={.6,.1,.025,.005,.001,.00025,.0001};
 #pragma omp parallel for
 for(int i=0;i<n;i++)r[i]=1e-5*u[i]*f[i];
 #pragma omp parallel
 {
 int a=n*omp_get_thread_num()/omp_get_num_threads(), b=n*(omp_get_thread_num()+1)/omp_get_num_threads();
 for(int q=0;q<7;q++){
  int k=K[q];
  double w=W[q];
  #pragma omp simd
  for(int i=max(k,a);i<b;i++)r[i]+=w*(u[i]-u[i-k])*f[i]*f[i-k];
  #pragma omp simd
  for(int i=a;i<min(n-k,b);i++)r[i]+=w*(u[i]-u[i+k])*f[i]*f[i+k];
 }
 }
}
int main(int argc,char**argv){
 double target=atof(argv[1]);string tag=argv[2];int its=atoi(argv[3]);
 ifstream("heights",ios::binary).read((char*)h,sizeof h);
 ifstream("gaps",ios::binary).read((char*)g,(2*n-1)*8);
 if(argc>=5)ifstream(argv[4],ios::binary).read((char*)D,sizeof D);
 for(int i=0;i<n;i++)f[i]=h[i]>0.00001;
 for(int i=0;i<2*n-1;i++)if(g[i]<1e-5)J[m++]=i;
 double rho=atof(argv[5]);static double raw[B];
 ifstream("roww",ios::binary).read((char*)raw,(2*n-1)*8);
 for(int j=0;j<m;j++)weights[j]=(J[j]>1900000?25.:1.)*pow(clamp(raw[J[j]],.50,2000.),rho);
 int refresh_every=argc>6?atoi(argv[6]):80;
 fftw_init_threads();fftw_plan_with_nthreads(omp_get_max_threads());
 plan=fftw_plan_dft_r2c_1d(B,a,T,64); inv=fftw_plan_dft_c2r_1d(B,T,a,64);
 memcpy(a,h,sizeof h);memset(a+n,0,(B-n)*sizeof(double));
 fftw_execute(plan);
 for(int i=0;i<L;i++)H[i]=T[i]*(4./n/B);
 conv(D,v,false);
 for(int j=0;j<m;j++)v[j]-=g[J[j]]*1e12;
 for (int i=0;i<n;++i)D[i]=max(D[i],-h[i]*.90e12);
 double bp=1,st=omp_get_wtime(),best=1e30;
 for(int it=0;it<=its;it++){
  if(it%refresh_every==0||it==its){
   refresh();
  }
  double vv=-1e30,ss=0.;int count=0;
  #pragma omp parallel for reduction(+:ss,count) reduction(max:vv)
  for(int j=0;j<m;j++){ y[j]=weights[j]*max(0.,v[j]+target);ss+=max(0.,v[j]+target)*max(0.,v[j]+target);vv=max(vv,v[j]);count+=v[j]>0; }
  if(it%25==0||it==its){
   double ma=0,mn=1e6;
   for(int i=0;i<n;i++)ma=max(ma,abs(D[i])),mn=min(mn,h[i]+D[i]*1e-12);
   cout<<it<<" t "<<omp_get_wtime()-st<<" rms "<<sqrt(ss/m)<<" max "<<vv<<" count "<<count<<" D "<<ma<<" index "<<J[max_element(v,v+m)-v]<<" min "<<mn<<endl;
   if(vv<best){best=vv;ofstream(tag+"best.vec",ios::binary).write((char*)D,sizeof D);}
   if(it%250==0)ofstream(tag+to_string(it)+".vec",ios::binary).write((char*)D,sizeof D);
   if(it==its||vv<=-.98*target||mn<0)ofstream(tag+"end.vec",ios::binary).write((char*)D,sizeof D);
   if(vv<=-.98*target||mn<0)break;
  }
  conv(y,u,true);
  const double weight=0.00012;
  #pragma omp parallel for
  for(int i=0;i<n;i++)u[i]+=weight*min(0.,D[i]+h[i]*.93e12);
  pre();
  double bpr=0,be=0,sp=0;
  #pragma omp parallel for reduction(+:bpr,be,sp)
  for(int i=0;i<n;i++){bpr+=u[i]*r[i];be+=(u[i]-old[i])*r[i];sp+=p[i]*u[i];old[i]=u[i];}
  double beta=max(0.,be/bp);
  if(beta*sp>.90*bpr)beta=0;
  bp=bpr;
  #pragma omp parallel for
  for(int i=0;i<n;i++)p[i]=beta*p[i]-r[i];
  conv(p,z,false);
  double al=0;
  for(int j=0;j<16;j++){
   double gp=0,hp=0;
   #pragma omp parallel for simd reduction(+:gp,hp)
   for(int i=0;i<m;i++){
    double s=v[i]+target+al*z[i];
    gp+=weights[i]*max(0.,s)*z[i];hp+=s>0?weights[i]*z[i]*z[i]:0.;
   }
   #pragma omp parallel for simd reduction(+:gp,hp)
   for(int i=0;i<n;i++){
    double dd=D[i]+h[i]*.93e12+al*p[i];
    gp+=weight*min(0.,dd)*p[i];hp+=dd<0?weight*p[i]*p[i]:0.;
   }
   if(abs(gp)<1.e-7*bpr)break;
   al-=gp/(hp+1.e-100);
   if(!(al>=0&&al<1.e12)){al=0;memset(p,0,sizeof p);break;}
  }
  #pragma omp parallel for
  for(int i=0;i<n;i++)D[i]+=al*p[i];
  int cut=0;
  for(int i=0;i<n;i++) if(D[i]<-h[i]*.99e12){ D[i]=-h[i]*.99e12;cut++; }
  if(cut>0){refresh();memset(p,0,sizeof p); continue;}
  #pragma omp parallel for
  for(int j=0;j<m;j++)v[j]+=al*z[j];
 }
}

