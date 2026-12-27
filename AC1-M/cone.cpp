#include <bits/stdc++.h>
using namespace std;
using Z=__int128;
const int n=989586, m=2*n-1;
string ids[]={"Pan","Plateau3","Zwischenstufe","L","M1","V","M"};
string show(Z x){if(x<0)return "-"+show(-x); if(x<10)return string(1,char(48+x));return show(x/10)+show(x%10);}
using V=vector<Z>;
V get(int i,int j){
 if(j>i)swap(i,j);
 string name=ids[i]+"-"+ids[j]+".dat";
 ifstream in(name,ios::binary);
 vector<unsigned char> data(18*m);
 if(!in.read((char*)data.data(),18*m)||in.peek()!=EOF)throw runtime_error(name);
 V v(m);
 for(int k=0;k<m;k++){
  auto p=&data[18*k];
  if(p[16]||p[17]||p[15]>=64)throw runtime_error("coefficient overflow");
  memcpy(&v[k],p,16);
 }
 return v;
}
int main(int argc,char**argv){
 int t=stoi(argv[1]);
 vector<V> b;
 for(int i=0;i<=t;i++) b.emplace_back(get(i,t));
 auto &y=b[t]; int j=max_element(y.begin(),y.end())-y.begin();
 cout<<"destination "<<ids[t]<<" k "<<j<<" peak "<<show(y[j])<<endl;
 Z margin=y[j]; long double rho=0;
 for(int i=0;i<t;i++)for(int l=0;l<=i;l++){
  auto a=get(i,l); Z c=a[j]-y[j],e=0; int k0=0;
  for(int k=0;k<m;k++){
   Z r=(a[k]-b[i][k])+(y[k]-b[l][k]); if(r<0)r=-r;
   if(r>e)e=r,k0=k;
  }
  cout<<ids[i]<<" "<<ids[l]<<" surplus "<<show(c)<<" error "<<show(e)<<" at "<<k0<<endl;
  margin=min(margin,c-e); if(c>0)rho=max(rho,(long double)e/c);
 }
 cout<<"margin "<<show(margin)<<" rho approx "<<setprecision(15)<<rho<<endl;
 return margin>0?0:1;
}
