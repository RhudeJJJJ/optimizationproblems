#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <string>
#include <cstdint>
using namespace std;
using u=uint32_t;
using wide=uint64_t;
using bytes=vector<unsigned char>;
// Adapted for this supplement from the Y verifier by J. J. Gebendorfer (Zenodo 25464848).
constexpr size_t B=1u<<22, L=24;
size_t n;
void require(bool b){ if(!b)throw runtime_error("verification failure"); }
mpz_class readint(const unsigned char* p,size_t w){
    mpz_class z;mpz_import(z.get_mpz_t(),w,-1,1,0,0,p);return z;
}
u power(u a,u e,u m){
    u r=1;
    while(e){if(e&1) r=wide(r)*a%m; a=wide(a)*a%m;e>>=1;}return r;
}
bool prime(u p){
    for(u i=2;i<=p/i;++i)if(p%i==0)return false;
    return p>=2;
}
void ntt(vector<u>& a,u root,u p){
    for(u i=1,j=0;i<B;i++){
        u bit=B/2;
        for(;j&bit;bit>>=1)j^=bit;
        j^=bit;
        if(i<j)swap(a[i],a[j]);
    }
    vector<u> tw(B/2);
    for(u s=1;s<B;s*=2){
        u w=power(root,B/(s*2),p);tw[0]=1;
        for(u j=1;j<s;j++)tw[j]=wide(tw[j-1])*w%p;
        for(u i=0;i<B;i+=2*s)for(u j=0;j<s;j++){
            u x=a[i+j],y=wide(a[i+j+s])*tw[j]%p;
            a[i+j]=x+y>=p?x+y-p:x+y;
            a[i+j+s]=x>=y?x-y:x+p-y;
        }
    }
}
u mod(const unsigned char* a,int w,u p){
    // base 2^32, explicitly little endian
    wide r=0;
    for(int j=w-4;j>=0;j-=4){
        u v=u(a[j])|(u(a[j+1])<<8)|(u(a[j+2])<<16)|(u(a[j+3])<<24);
        r=((r<<32)+v)%p;
    }
    return r;
}
void audit(const bytes& raw,int w,const bytes& out,const mpz_class& bound){
    mpz_class product=1;int count=0;
    for(u k=511;k>0 && product<=bound;--k){
        u p=k*B+1;
        if(!prime(p))continue;
        u a=2;
        while(a<p && power(a,(p-1)/2,p)!=p-1)++a;
        require(a<p);
        u root=power(a,k,p);
        require(power(root,B,p)==1 && power(root,B/2,p)==p-1);
        vector<u> z(B);
        for(size_t i=0;i<n;++i)z[i]=mod(&raw[i*w],w,p);
        ntt(z,root,p);
        for(u &x:z)x=wide(x)*x%p;
        ntt(z,power(root,p-2,p),p);
        u inv=power(B,p-2,p);
        for(size_t i=0;i<B;++i){
            u want=i<2*n-1?mod(&out[i*L],L,p):0;
            require(wide(z[i])*inv%p==want);
        }
        product*=p;++count;
        cerr<<"NTT mod "<<p<<" OK\n";
    }
    require(product>bound);
    cerr<<"All coefficients verified with "<<count<<" primes.\n";
}
int main(int argc,char**argv){
    require(argc==4);
    n=stoul(argv[2]);require(n==989586||n==1979172); int w=8;
    bytes raw(n*w),a(n*L),b(2*n*L);
    ifstream input(argv[1],ios::binary);
    require(bool(input.read((char*)raw.data(),raw.size())) && input.peek()==EOF);
    mpz_class S=0,hmax=0,M=0,U=0,T=0,D=0;
    size_t peak=0,c=0,j=0;
    for(size_t i=0;i<n;i++){
        copy_n(&raw[i*w],w,&a[i*L]);
        auto h=readint(&raw[i*w],w); S+=h; hmax=max(hmax,h);
    }
    mpz_class bound=n*hmax*hmax;
    require(S>0 && bound<(mpz_class(1)<<192));
    mpz_class X=readint(a.data(),a.size());X*=X;
    require(mpz_sizeinbase(X.get_mpz_t(),2)<=8*b.size());
    mpz_export(b.data(),nullptr,-1,1,0,0,X.get_mpz_t());
    for(size_t i=0;i<2*n-1;i++){
        auto v=readint(&b[i*L],L);require(v<=bound);T+=v;
        if(v>M){U=M;j=peak;M=v;peak=i;c=1;}
        else if(v==M)c++;
        else if(v>U){U=v;j=i;}
    }
    require(T==S*S && c==1 && U<M);
    for(size_t i=0;i<n;i++)if(i<=peak&&peak-i<n)
        D+=readint(&raw[i*w],w)*readint(&raw[(peak-i)*w],w);
    require(D==M);
    audit(raw,w,b,bound);
    if(string(argv[3])!="-"){
        ofstream os(argv[3],ios::binary);
        os.write((char*)b.data(),b.size());os.close();require(bool(os));
    }
    cout<<S<<" "<<M<<" "<<peak<<" "<<c<<" "<<j<<" "<<M-U<<"\n";
}
