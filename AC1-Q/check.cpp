// AC1: compute the linear autoconvolution by a single integer square.
// Build: g++ -std=c++17 -O3 check.cpp -lgmpxx -lgmp -o check
// Input on stdin: nonnegative heights, whitespace-separated, decimal.
// Optional --dump: also output every coefficient on stderr.
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>
#include <algorithm>
#include <climits>
#include <cstdint>

using Z = mpz_class;
using std::size_t;
static void check(bool b, const char* message) {
    if (!b) throw std::runtime_error(message);
}
static std::string decimal(const Z& num, const Z& den, unsigned precision, bool up) {
    Z factor;
    mpz_ui_pow_ui(factor.get_mpz_t(), 10, precision);
    Z q = (num*factor+(up?Z(den-1):Z(0)))/den;
    std::string result = q.get_str();
    if (result.size() <= precision) result.insert(0, precision+1-result.size(), '0');
    result.insert(result.size()-precision, 1, '.');
    return result;
}
int main(int argc, char **argv) try {
    bool dump = argc == 2 && std::string(argv[1]) == "--dump";
    check(argc == 1 || dump, "use stdin, optional --dump");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::vector<Z> a;
    Z sum=0;
    for (std::string value; std::cin >> value;) {
        check(value.find_first_not_of("0123456789") == std::string::npos, "non-decimal or negative input");
        a.emplace_back(value,10);
        sum+=a.back();
    }
    check(std::cin.eof() && sum>0, "input error or zero total");
    size_t n=a.size();
    Z den=sum*sum;
    // Each coefficient is nonnegative, and the sum of ALL coefficients is sum^2.
    // Thus B=2^(8*w)>sum^2 prevents any carry between coefficients.
    static_assert(CHAR_BIT==8);
    size_t w = (mpz_sizeinbase(den.get_mpz_t(),2)+7)/8;
    check(n < SIZE_MAX/w/2, "input size overflow");
    size_t length=2*n-1;
    std::vector<unsigned char> packed(length*w,0);
    for(size_t i=0;i<n;++i) {
        size_t used=0;
        mpz_export(packed.data()+w*i,&used,-1,1,0,0,a[i].get_mpz_t());
        check(used<=w,"input does not fit");
    }
    Z square;
    mpz_import(square.get_mpz_t(),n*w,-1,1,0,0,packed.data());
    square*=square;
    std::fill(packed.begin(),packed.end(),0);
    check(mpz_sizeinbase(square.get_mpz_t(),2)<=8*w*length, "square does not fit");
    mpz_export(packed.data(),nullptr,-1,1,0,0,square.get_mpz_t());

    Z first=-1,second=-1,total=0,c;
    size_t i1=0, i2=0, multiplicity=0;
    for(size_t k=0;k<length;++k) {
        mpz_import(c.get_mpz_t(),w,-1,1,0,0,packed.data()+k*w);
        total+=c;
        if(dump) std::cerr<<c<<"\n";
        if (c>first) {
            second=first; i2=i1;
            first=c; i1=k;
            multiplicity=1;
        } else {
            if(c==first) ++multiplicity;
            if(c>second) { second=c; i2=k; }
        }
    }
    check(total==den,"sum of all coefficients mismatch");
    auto direct=[&](size_t k) {
        Z x=0;
        for(size_t i=(k>=n ? k-n+1 : 0); i<n && i<=k; ++i) x+=a[i]*a[k-i];
        return x;
    };
    check(direct(i1)==first, "direct peak check failed");
    if (length>1) check(direct(i2)==second, "direct second check failed");
    Z num=2*n*first;
    mpq_class ratio(num,den); ratio.canonicalize();
    std::cout<<"N="<<n<<"\nS="<<sum<<"\nwidth_bytes="<<w<<"\nlinear_coefficients="<<length
             <<"\npeak="<<first<<"\npeak_index="<<i1<<"\npeak_multiplicity="<<multiplicity<<"\n";
    if(length>1) std::cout<<"second="<<second<<"\nsecond_index="<<i2<<"\ngap="<<(first-second)<<"\n";
    std::cout<<"numerator="<<num<<"\ndenominator="<<den<<"\nratio="<<ratio
             <<"\ntruncated_50="<<decimal(num,den,50,false)<<"\nceiling_18="<<decimal(num,den,18,true)<<"\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;}
