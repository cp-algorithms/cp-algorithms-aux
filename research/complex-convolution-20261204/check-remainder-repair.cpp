#undef main
#include <cassert>
#include <cstdio>
#include <random>

int main() {
    using namespace product_check;
    using words=std::vector<uint32_t>;
    const std::array<uint32_t,4> pts{7,21,5,11};
    std::mt19937 rng(19481);
    size_t planted=0,collisions=0,ambiguous=0;
    for(size_t trial=0;trial<18;++trial) {
        size_t n=trial==17 ? size_t(1)<<19 : 117+rng()%500,m=n;
        words a(n),b(m),expected(n+m-1);
        if(trial==17) {
            std::fill(a.begin(),a.end(),prime-1);std::fill(b.begin(),b.end(),prime-1);
            for(size_t j=0;j<expected.size();++j)expected[j]=std::min(j+1,expected.size()-j);
        } else {
            for(auto& v:a)v=rng()%prime;
            for(auto& v:b)v=rng()%prime;
            for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j)
                expected[i+j]=(expected[i+j]+uint64_t(a[i])*b[j])%prime;
        }
        auto x=fold_four(a,pts),y=fold_four(b,pts);
        auto alter=[](words& out,size_t j,uint32_t e){out[j]=(out[j]+e)%prime;};
        auto c=expected;
        for(size_t j=0;j<8;++j) {
            size_t k=j+block*(rng()%((c.size()-1-j)/block+1));
            alter(c,k,1+rng()%(prime-1));
        }
        assert(repair(c,x,y,fold_four(c,pts),pts) && c==expected);
        planted+=8;
        if(trial==17) {
            alter(c,n/2,117);alter(c,n+n/2,5551);
            assert(repair(c,x,y,fold_four(c,pts),pts) && c==expected);
            planted+=2;
        }
        // Add (T-s0)(T-s1)+13 to class zero. Two point values mimic
        // a single error; an independent point sees the remaining quadratic.
        uint32_t constant=uint64_t(pts[0])*pts[1]%prime;
        alter(c,0,constant+13);alter(c,block,prime-pts[0]-pts[1]);alter(c,2*block,1);
        assert(repair(c,x,y,fold_four(c,pts),pts) && c!=expected);
        auto z=fold_four(c,pts);
        assert(agrees(x[0],y[0],z[0],pts[0]) && agrees(x[1],y[1],z[1],pts[1]));
        assert(!agrees(x[2],y[2],z[2],pts[2]));
        ++collisions;
        std::array<uint32_t,4> repeat{7,prime-7,5,11};
        c=expected;alter(c,0,812);
        assert(!repair(c,fold_four(a,repeat),fold_four(b,repeat),fold_four(c,repeat),repeat));
        ++ambiguous;
        c=expected;alter(c,1,103);
        assert(certified<true>(a,b,c) && c==expected);
        ++planted;
    }
    std::printf("%u: %zu planted errors recovered, %zu two-point collisions detected, %zu ambiguous locations rejected\n",
                prime,planted,collisions,ambiguous);
}
