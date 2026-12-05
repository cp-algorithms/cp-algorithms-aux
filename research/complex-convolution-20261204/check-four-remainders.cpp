#undef main
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>

int main() {
    using namespace product_check;
    std::mt19937 random(391266);
    size_t lanes=0;
    for(size_t n : {0,1,3,7,8,9,63,64,65,1023,1024,1025,524288,1048575}) {
        std::vector<uint32_t> a(n);
        for(int pattern=0;pattern<2;++pattern) {
            for(auto& x : a)x=pattern ? prime-1 : random()%prime;
            std::array<uint32_t,4> s{0,1,prime-1,uint32_t(1+random()%(prime-1))};
            auto result=fold_four(a,s);
            for(size_t q=0;q<s.size();++q) {
                product_check::remainder expected{};
                for(size_t i=n;i-->0;) {
                    auto& e=expected[i%block];
                    e=(uint64_t(e)*s[q]+a[i])%prime;
                }
                assert(result[q]==expected);
                lanes+=block;
            }
        }
    }
    std::printf("%zu remainder lanes matched scalar polynomial division\n",lanes);
}
