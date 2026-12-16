// Execute the same source as ordinary C++ with virtual one-lane blocks.
#include <numeric>
#include <iostream>
#include <vector>
#include <stdexcept>
#define __global__
#define __device__
struct Index {unsigned x;};
Index blockIdx, blockDim{1}, threadIdx{0};
#include "routes.cu"
static void check(bool ok) { if (!ok) throw std::runtime_error("route mismatch"); }
int main() {
    const U n=105*105;
    std::vector<Byte> a(n),b(n),tmp(80*n),out(n+1,254),lut(105);
    U ranks[]={105,315,525,1575,735,2205,3675,11025};
    for(U k=0;k<105;k++) {
        U j=0;
        while (j<8 && ranks[j]!=11025/std::gcd(k,105u)) ++j;
        check(j<8); lut[k]=j;
    }
    for(U i=0;i<n;i++) {a[i]=i/105; b[i]=i%105;}
    auto run=[&](auto f) {
        for(blockIdx.x=0;blockIdx.x<n+1;blockIdx.x++)
            f(a.data(),b.data(),tmp.data(),out.data(),lut.data(),n);
        check(out[n]==254);
    };
    auto test=[&](auto f) {
        std::fill_n(out.begin(),n,253);
        run(f);
        for(U i=0;i<n;i++) {
            check(a[i]==i/105 && b[i]==i%105);
            check(out[i]<8 && ranks[out[i]]==11025/std::gcd(105+i/105-i%105,105u));
        }
    };
    run(publish_trace);
    for(U i=0;i<n;i++) for(U t=0;t<35;t++) for(U c=0;c<2;c++) {
        U word=((c?b[i]:a[i])+3*t)%105;
        check(tmp[(2*t+c)*n+i]==word%3);
        if(t%7==0) check(tmp[(70+2*(t/7)+c)*n+i]==word);
    }
    test(read_trace);
    for(U j=0;j<80;j++) tmp[j*n+j]^=1;
    run(read_trace);
    for(U j=0;j<80;j++) check(out[j]==255);
    run(publish_checkpoint); test(read_checkpoint);
    run(publish_joint); test(read_code);
    run(publish_direct); test(read_code);
    test(fused_joint); test(flat); test(lookup); test(roundtrip);
    std::cout<<"PASS 11025 pairs, 7 routes, full trace, 80 mutations, reverse checks and tail guard\n";
}
