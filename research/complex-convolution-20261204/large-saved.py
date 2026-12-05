from prepare import here,work,store
from quarters import once
source=(here/"gaussian-interval.cpp").read_text()
marker="            if(p < 3 || p >= (uint64_t(1) << 31) || !is_prime(p)) {return;}"
source=once(source,marker,"            if(p==998244353) {d=1;root=911660635;a=31348;b=3943;a2=3943;b2=-31348;available=true;return;}\n"+marker)
store("large-oriented",source)
marker="        static void mul_branches(auto& a, auto const& b, bool square) {"
source=once(source,marker,(here/"large-saved.hpp").read_text()+
            "        template<bool save_inputs=false> static void mul_branches(auto& a, auto& b, bool square) {")
marker="                    if constexpr(cvector::fuse_forward) {"
source=once(source,marker,"""                    if constexpr(save_inputs) {
                        assert(!square && as<=n && bs<=n && d==1);
                        auto sa=std::span<uint32_t>(a.data(),as),sb=std::span<uint32_t>(b.data(),bs);
                        if(negative) {
                            saved_gaussian<true>(A,sa,seed_a);saved_gaussian<true>(B,sb,seed_b);
                            A.template cache_product<true>(B);
                        } else {
                            saved_gaussian<false>(A,sa,seed_a);saved_gaussian<false>(B,sb,seed_b);
                            A.template cache_product<false>(B);
                        }
                    } else if constexpr(cvector::fuse_forward) {""")
marker="        if (!constant_product(a,b)) gaussian_ring::mul_branches(a,b,false);"
source=once(source,marker,"""        if (!constant_product(a,b)) {
            constexpr size_t full=1<<24;
            if(gaussian_ring::length(n,m)==full && std::max(n,m)<=full)
                gaussian_ring::mul_branches<true>(a,b,false);
            else gaussian_ring::mul_branches(a,b,false);
        }""")
store("large-saved",source)
