namespace gaussian_blocks {
using namespace shallow;
constexpr uint32_t p=998244353;
using F=arithmetic<p>;
using Q=quadratic<modint<p>>;
using word=uint32_t;
constexpr word product(word a,word b) {return uint64_t(a)*b%p;}
u32x8 scaled(u32x8 x,u32x8 y_montgomery) {
    return reduce_once(montgomery_mul(x,y_montgomery,p,F::inv),p);
}
struct powers {
    u32x8 values[4], jump;
    powers(word multiplier,word initial=1) {
        word t=product(initial,F::r32);
        for(auto& group:values) for(int i=0;i<8;++i) {
            group[i]=t; t=product(t,multiplier);
        }
        jump=u32x8{}+product(F::power(multiplier,32),F::r32);
    }
    u32x8 next(size_t k) {
        auto& group=values[(k>>3)&3];
        auto current=group; group=scaled(group,jump); return current;
    }
};
std::array<vpoint,2> lift(u32x8 input,u64x4& state,Q::lattice const& basis) {
    state^=state<<13;state^=state>>7;state^=state<<17;
    u32x8 noise=u32x8(state);
    return {Q::lift_four<true>(i32x4(__builtin_shufflevector(input,input,0,1,2,3)),i32x4(__builtin_shufflevector(noise,noise,0,2,4,6)),basis),
            Q::lift_four<true>(i32x4(__builtin_shufflevector(input,input,4,5,6,7)),i32x4(__builtin_shufflevector(noise,noise,1,3,5,7)),basis)};
}
// Divide x^n-1 into B factors x^h-z. The change x -> a*y, a^h*i=z,
// makes every leaf the same ordinary Gaussian product modulo y^h-i.
void multiply(auto& a,auto& b,size_t n,size_t levels) {
    Q::init();
    const Q::lattice basis;
    const size_t need=a.size()+b.size()-1,blocks=size_t(1)<<levels,h=n/blocks;
    assert(n%(blocks*8)==0 && (p-1)%(4*n)==0 && Q::root==911660635);
    const word root=F::power(3,(p-1)/n), base=F::power(3,(p-1)/(4*h));
    const word inv_base=F::power(base,p-2), normalize=F::power(blocks,p-2);
    // Input storage uses a raw allocator. Padding is part of the polynomial.
    auto pad=[n](auto& v) {
        auto m=v.size(); v.resize(n); std::fill(v.begin()+m,v.end(),0);
    };
    pad(a);pad(b);
    std::vector<word> inverse(blocks),leaf(blocks);
    for(size_t width=1,len=n;width<=blocks;width*=2,len/=2) {
        for(size_t slot=0;slot<width;++slot) {
            size_t j=0;
            for(size_t t=1;t<width;t*=2) j=2*j+bool(slot&t);
            if(width==blocks) {leaf[slot]=product(F::power(root,j),inv_base); continue;}
            const size_t off=slot*len,half=len/2;
            word w=F::power(root,j*half);
            inverse[width+slot]=F::power(w,p-2);
            auto split=[&](auto& v) {
                for(size_t i=off;i<off+half;i+=8) {
                    auto x=load(v,i),y=load(v,i+half);
                    if(slot!=0)y=F::mul(y,w);
                    save(v,i,F::add(x,y)); save(v,i+half,F::sub(x,y));
                }
            };
            split(a);split(b);
        }
    }
    spectrum_vector x(h/flen),y(h/flen);
    auto sa=Q::seed(),sb=Q::seed();
    auto scale=vz+double(flen)/h;
    for(size_t block=0;block<blocks;++block) {
        size_t off=block*h;
        powers twist(leaf[block]);
        for(size_t i=0;i<h;i+=8) {
            auto s=twist.next(i);
            auto u=lift(scaled(load(a,off+i),s),sa,basis),v=lift(scaled(load(b,off+i),s),sb,basis);
            x[i/flen]=u[0];x[i/flen+1]=u[1];y[i/flen]=v[0];y[i/flen+1]=v[1];
        }
        multiply_quarter<2>(x,y);
        powers untwist(F::power(leaf[block],p-2),normalize);
        for(size_t i=0;i<h;i+=8) {
            auto u=Q::project<true>(x[i/flen]*scale,false,basis);
            auto v=Q::project<true>(x[i/flen+1]*scale,false,basis);
            save(a,off+i,scaled(__builtin_shufflevector(u,v,0,1,2,3,4,5,6,7),untwist.next(i)));
        }
    }
    for(size_t width=blocks/2,len=2*h;width>0;width/=2,len*=2) {
        for(size_t slot=0;slot<width;++slot) {
            size_t off=slot*len,half=len/2;
            for(size_t i=off;i<off+half;i+=8) {
                auto x=load(a,i),y=load(a,i+half),difference=F::sub(x,y);
                if(slot!=0) difference=F::mul(difference,inverse[width+slot]);
                save(a,i,F::add(x,y));save(a,i+half,difference);
            }
        }
    }
    a.resize(need);
}
}
