// Exact one-sided grid budgets for all promised nine-ring inputs.
// Compile with: g++ -std=c++17 -O3 composite_bound.cpp -o composite_bound
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>

using I = std::int64_t;
using Row = std::array<I,9>;
constexpr Row p{3,5,7,11,13,17,19,23,29};
constexpr I M = 3234846615LL;
constexpr I B = 10920;


struct Worst {
    I mass = 0, slack = 1, message = 0;
    int site = 0, sign = 0;
    Row residues{};
    void update(I v, I room, int i, int s, I x, const Row& r) {
        // Each partial magnitude < 9*M/2. Both products below are < 2e15.
        if (v*slack > mass*room)
            *this = {v,room,x,i,s,r};
    }
};

int main() {
    std::array<std::array<I,29>,9> grid{};
    for (int i=0; i<9; ++i) {
        I m = M/p[i], inv = 1;
        while ((m*inv)%p[i]!=1) ++inv;
        for (I y=0; y<p[i]; ++y)
            grid[i][y] = ((inv*y+p[i]/2)%p[i]-p[i]/2)*m;
    }
    Worst worst;
    I count = 0;
    for (I x=0; x<=B; ++x) {
        Row r{},load{};
        for (int i=0; i<9; ++i) {
            r[i]=x%p[i];
            load[i]=grid[i][r[i]];
        }
        auto visit = [&]() {
            ++count;
            // For mark i, each cut before i sees a left prefix,
            // every later cut sees a right suffix. Separate their signs.
            I total = 0;
            for (I a:load) total += a;
            Row prefix{};
            I sum=0, pos=0, neg=0;
            for (int j=0; j<8; ++j) {
                sum += load[j];
                prefix[j]=sum;
                pos += std::max<I>(0,total-sum);
                neg += std::max<I>(0,sum-total);
            }
            for (int i=0; i<9; ++i) {
                // Clean sites only need to avoid false windows. The
                // margin 7507 rounds 15015-7507.5 down to an integer.
                I inner = r[i]==x%p[i] ? 7507 : 7000;
                worst.update(pos,inner+x-B/2,i,-1,x,r);
                worst.update(neg,inner-x+B/2,i,+1,x,r);
                if (i==8) break;
                I a=prefix[i], b=total-a;
                pos += std::max<I>(0,a)-std::max<I>(0,b);
                neg += std::max<I>(0,-a)-std::max<I>(0,-b);
            }
        };
        visit();
        for (int i=0; i<9; ++i) {
            I ri=r[i];
            for (I y=0; y<p[i]; ++y) if (y!=ri) {
                r[i]=y;
                load[i]=grid[i][y];
                visit();
                for (int j=i+1; j<9; ++j) {
                    I rj=r[j];
                    for (I z=0; z<p[j]; ++z) if (z!=rj) {
                        r[j]=z;
                        load[j]=grid[j][z];
                        visit();
                    }
                    r[j]=rj;
                    load[j]=grid[j][rj];
                }
            }
            r[i]=ri;
            load[i]=grid[i][ri];
        }
    }
    assert(count==10921LL*6007);
    std::cout << "{\n  \"cases\": " << count << ",\n  \"message\": " << worst.message
              << ",\n  \"site\": " << worst.site << ",\n  \"sign\": " << worst.sign
              << ",\n  \"mass\": " << worst.mass << ",\n  \"slack\": " << worst.slack
              << ",\n  \"received\": [";
    for (int k=0; k<9; ++k) std::cout << (k?", ":"") << worst.residues[k];
    std::cout << "]\n}\n";
}
