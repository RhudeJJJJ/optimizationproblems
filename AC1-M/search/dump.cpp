#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <cassert>
using namespace std;
int main(int argc,char**argv){
size_t n=atoi(argv[1]),w=atoi(argv[2]),L=24;
vector<unsigned char> a(n*L),b(2*n*L);
mpz_class S,M,T,X,Y,Z,U,D;size_t k=0,c=0,j=0;
for(size_t i=0;i<n;i++){auto p=&a[i*L];assert(fread(p,1,w,stdin)==w);mpz_import(X.get_mpz_t(),w,-1,1,0,0,p);S+=X;}
assert(getchar()==EOF && n<=(1<<24)&&w<=16);
mpz_import(X.get_mpz_t(),a.size(),-1,1,0,0,a.data());Y=X*X;
mpz_export(b.data(),nullptr,-1,1,0,0,Y.get_mpz_t());
fwrite(b.data(),1,b.size(),fopen(argv[3],"wb"));
for(size_t i=0;i<2*n-1;i++){mpz_import(Z.get_mpz_t(),L,-1,1,0,0,&b[i*L]);T+=Z;if(Z>M){U=M;j=k;M=Z;k=i;c=1;}else if(Z==M)c++;else if(Z>U){U=Z;j=i;}}
assert(T==S*S);
for(size_t i=0;i<n;i++)if(k>=i&&k-i<n){mpz_import(X.get_mpz_t(),w,-1,1,0,0,&a[i*L]);mpz_import(Y.get_mpz_t(),w,-1,1,0,0,&a[(k-i)*L]);D+=X*Y;}
assert(D==M);cout<<S<<" "<<M<<" "<<k<<" "<<c<<" "<<j<<" "<<M-U<<endl;
}

