// AC1 independent integer NTT audit. Build: g++ -std=c++17 -O3 ntt.cpp -lgmpxx -lgmp -o ntt
// Input: whitespace-separated nonnegative decimal integers on stdin.
// Optional --dump: send all linear coefficients to stderr.
#include <cstdint>
#include <limits>
#include <iostream>
#include <string>
#include <stdexcept>
#include <vector>
#include <utility>
#include <gmpxx.h>

using U = uint32_t;
using Wide = uint64_t;
using Int = mpz_class;
using Row = std::vector<U>;
static void require(bool b) {if(!b)throw std::runtime_error("invalid input or inconsistency");}
static bool prime(U p) {
    if(p<2)return false;
    for(U i=2;i<=p/i;++i)if(p%i==0)return false;
    return true;
}
static U power(Wide x,U k,U p) {
    Wide r=1;
    while(k) {
        if (k&1) r=(r*x)%p;
        x=(x*x)%p;
        k>>=1;
    }
    return r;
}
// Decimation in time. Root is a primitive n-th root of unity.
static void transform(Row &f,U p,U root) {
    U n=f.size();
    U j=0;
    for(U i=1;i<n;++i) {
        U b=n/2;
        while(j&b) {j^=b;b>>=1;}
        j|=b;
        if(i<j) std::swap(f[i],f[j]);
    }
    Row w(n/2,1);
    for(U i=1;i<n/2;++i)w[i]=(Wide(w[i-1])*root)%p;
    for(U m=1;m<n;m*=2) {
        U stride=n/(2*m);
        for(U i=0;i<n;i+=2*m) {
            for(U k=0;k<m;++k) {
                U a=f[i+k], b=(Wide(f[i+m+k])*w[k*stride])%p;
                f[i+k]=a+b>=p?a+b-p:a+b;
                f[i+m+k]=a>=b?a-b:a+p-b;
            }
        }
    }
}
int main(int argc,char **argv)try {
    bool dump=argc==2&&std::string(argv[1])=="--dump";
    require(argc==1||dump);
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cerr.tie(nullptr);
    std::cerr.unsetf(std::ios::unitbuf);
    std::vector<Int> a;
    Int sum=0;
    std::string s;
    while(std::cin>>s){
        require(!s.empty());
        Int x=0;
        for(char d:s){require('0'<=d&&d<='9'); x=x*10+(d-'0');}
        a.push_back(x); sum+=x;
    }
    require(sum>0&&std::cin.eof()&&a.size()<=(1u<<24));
    U n=a.size(), length=2*n-1;
    U size=2;
    while(size<length)size*=2;
    Int upper=sum*sum;
    std::vector<Int> coeff(length,0);
    Int modulus=1;
    std::cout<<"transform_length="<<size<<"\n";
    for(U candidate=(1u<<31)/size-1;modulus<=upper;--candidate){
        require(candidate>0);
        U p=candidate*size+1;
        if(!prime(p))continue;
        U root=1;
        for(U x=2;x<p&&power(root,size/2,p)!=p-1;++x)root=power(x,candidate,p);
        require(power(root,size,p)==1&&power(root,size/2,p)==p-1);
        std::cout<<"prime="<<p<<" root="<<root<<"\n";
        Row f(size,0);
        for(U i=0;i<n;++i) f[i]=mpz_fdiv_ui(a[i].get_mpz_t(),p);
        transform(f,p,root);
        for(U &v:f)v=(Wide(v)*v)%p;
        transform(f,p,power(root,p-2,p));
        U scale=power(size,p-2,p);
        U inverse=power(mpz_fdiv_ui(modulus.get_mpz_t(),p),p-2,p);
        for(U i=0;i<length;++i) {
            U value=(Wide(f[i])*scale)%p;
            U old=mpz_fdiv_ui(coeff[i].get_mpz_t(),p);
            U delta=(Wide(value+p-old)*inverse)%p;
            coeff[i]+=modulus*delta;
        }
        for(U i=length;i<size;++i)require(f[i]==0);
        modulus*=p;
    }
    std::cout<<"modulus_product="<<modulus<<"\n";
    U best=0,runner=0;
    Int total=0;
    for(U i=0;i<length;++i){
        require(0<=coeff[i]&&coeff[i]<=upper);
        total+=coeff[i];
        if(dump)std::cerr<<coeff[i]<<"\n";
        if(coeff[i]>coeff[best]) {runner=best;best=i;}
        else if(i!=best&&(runner==best||coeff[i]>coeff[runner]))runner=i;
    }
    require(total==upper);
    U ties=0;
    for(const Int &x:coeff)if(x==coeff[best])++ties;
    Int num=coeff[best]*(2*n);
    mpq_class ratio(num,upper);ratio.canonicalize();
    std::cout<<"N="<<n<<"\nS="<<sum<<"\nlinear_coefficients="<<length<<"\npeak="<<coeff[best]<<"\npeak_index="<<best<<"\npeak_multiplicity="<<ties<<"\n";
    if(length>1)std::cout<<"second="<<coeff[runner]<<"\nsecond_index="<<runner<<"\ngap="<<coeff[best]-coeff[runner]<<"\n";
    std::cout<<"ratio="<<ratio<<"\n";
    Int q;
    num*=Int("1000000000000000000");
    mpz_cdiv_q(q.get_mpz_t(),num.get_mpz_t(),upper.get_mpz_t());
    std::string out=q.get_str();
    if(out.size()<19)out.insert(0,19-out.size(),'0');
    out.insert(out.size()-18,1,'.');
    std::cout<<"ceiling_18="<<out<<"\n";
    return 0;
}catch(std::exception &e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
