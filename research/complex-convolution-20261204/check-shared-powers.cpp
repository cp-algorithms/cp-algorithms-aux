#undef main
#include <random>

int main() {
    using namespace product_check;
    std::mt19937 rng(312363);
    size_t checks=0;
    for(size_t n: {0,1,7,8,9,63,64,65,1023,1024,1025,8191,8192,8193,32768,524288,1048575}) {
        std::vector<uint32_t> words(n);
        for(int pattern=0;pattern<2;++pattern) {
            for(auto& x:words)x=pattern ? prime-1 : rng()%prime;
            points_type points{0,1,prime-1,uint32_t(rng()%prime)};
            auto table=powers(points,n);
            auto whole=fold_with(words,table);
            accumulator chunks;
            constexpr size_t tile=8192;
            std::vector<size_t> starts;
            for(size_t i=0;i<n;i+=tile)starts.push_back(i);
            std::shuffle(starts.begin(),starts.end(),rng);
            for(auto i:starts)chunks.append(std::span(words).subspan(i,std::min(tile,n-i)),table.data()+i/block);
            auto tiled=chunks.finish();
            for(size_t q=0;q<4;++q) {
                product_check::remainder want{};
                for(size_t i=n;i-->0;)want[i%block]=(uint64_t(want[i%block])*points[q]+words[i])%prime;
                assert(whole[q]==want && tiled[q]==want);
                checks+=2*block;
            }
        }
    }
    std::printf("%zu whole and shuffled-tile remainder lanes matched scalar polynomial division\n",checks);
}
