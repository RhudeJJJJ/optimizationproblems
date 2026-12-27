#include <gmpxx.h>
#include <vector>
#include <cstdio>
#include <stdexcept>
#include <algorithm>
#include <string>
using namespace std;
// Exact nonnegative convolution. Inputs are little-endian arrays of unsigned 64-bit words.
using bytes=vector<unsigned char>;
void check(bool b){if(!b)throw runtime_error("invalid input or output");}
mpz_class readnum(const unsigned char*p,size_t n){mpz_class z;mpz_import(z.get_mpz_t(),n,-1,1,0,0,p);return z;}
struct Data {
 mpz_class v,s,m;
 Data(const char*path,size_t n,bool rev){
  bytes b(18*n); FILE* f=fopen(path,"rb");check(f!=nullptr);
  bytes raw(n*8);check(fread(raw.data(),8,n,f)==n&&fgetc(f)==EOF);fclose(f);
  for(size_t i=0;i<n;++i){
   auto p=&raw[(rev?n-1-i:i)*8];
   copy_n(p,8,&b[i*18]);auto x=readnum(p,8);s+=x;if(x>m)m=x;
  }
  v=readnum(b.data(),b.size());
 }
};
int main(int argc,char**argv){
 constexpr size_t n=989586;
 check(argc>=3&&argc<=5);bool dual=argc==4;
 Data x(argv[1],n,dual);
 size_t L=2*n-1;
 if(argc==5){
  Data y(argv[3],n,false);check(x.s*y.m < (mpz_class(1)<<144));x.v*=y.v;
 }else if(dual){
  Data y(argv[3],L,false);
  check(x.s*y.m < (mpz_class(1)<<144));
  x.v*=y.v;L+=n-1;
 }else{
  check(x.s*x.m < (mpz_class(1)<<144));
  x.v*=x.v;
 }
 bytes b(18*L);check(mpz_sizeinbase(x.v.get_mpz_t(),2)<=8*b.size());
 mpz_export(b.data(),nullptr,-1,1,0,0,x.v.get_mpz_t());
 FILE*f=fopen(argv[2],"wb");check(f!=nullptr);
 size_t cnt=dual?n:L;
 check(fwrite(b.data()+(dual?18*(n-1):0),18,cnt,f)==cnt&&fclose(f)==0);
}
