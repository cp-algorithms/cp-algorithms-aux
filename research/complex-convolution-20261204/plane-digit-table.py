"""Lift the low word once per table entry; the high word adds to the first coordinate."""
import re
from prepare import work,store
from quarters import once

for tag in ("billion","regular"):
    for log in ((13,16) if tag=="billion" else (16,)):
        s=(work/(tag+"-word-plane-centered.cpp")).read_text()
        at=s.index("namespace cubic_fft {")
        head,s=s[:at],s[at:]
        if log==13:
            s=once(s,"constexpr int plane_bits=18;","constexpr int plane_bits=19;")
            p=1000000007
            orig=next(z for z in s.splitlines() if z.startswith("constexpr uint32_t projection[2][3]="))
            lhs,rows=orig.split("=")
            scale=pow(1<<(2*(16-log)),-1,p)
            s=once(s,orig,lhs+"="+re.sub(r"\d+",lambda m:str(int(m[0])*scale%p),rows))
        mark="        auto bias=input_bias<operand>(input);"
        table="""        constexpr int log=TABLE_LOG,length=1<<log,half=length/2;
        constexpr int u=plane_kernel[operand][0],v=plane_kernel[operand][2];
        constexpr int uh=plane_kernel[operand][1],vh=plane_kernel[operand][3];
        constexpr uint32_t inverse=[] {
            uint32_t y=1;
            for(int j=0;j<4;++j)y*=2-p*y;
            return y;
        }();
        constexpr uint32_t first_multiplier=uint32_t(int(quotients[operand][0]))*inverse;
        constexpr uint32_t second_multiplier=uint32_t(int(quotients[operand][1]))*inverse;
        constexpr int width=std::abs(u)+std::abs(v),height=std::abs(uh)+std::abs(vh);
        static_assert((p+length-1)/length+(width+1)/2+(width+2*length-1)/(2*length)<(1<<(plane_bits-1)));
        static_assert((height+1)/2+(height+2*length-1)/(2*length)<(1<<(31-plane_bits)));
        constexpr uint32_t sign=1u<<(plane_bits-1);
        alignas(64) std::array<int32_t,length> table;
        for(uint32_t j=0;j<length;++j) {
            auto a=int((j*first_multiplier-uint16_t(bias.digits)+half)&(length-1))-half;
            auto b=int((j*second_multiplier-uint16_t(bias.digits>>16)+half)&(length-1))-half;
            auto l=(int64_t(j)-bias.l-int64_t(a)*u-int64_t(b)*v)/length;
            auto h=(-int64_t(bias.h)-int64_t(a)*uh-int64_t(b)*vh)/length;
            table[j]=std::bit_cast<int32_t>(uint32_t(l+sign)|(uint32_t(h)<<plane_bits));
        }
""".replace("TABLE_LOG",str(log))
        s=once(s,mark,mark+"\n"+table)
        start=s.index("            auto [lo,hi]=word_digits")
        end=s.index("            save(answer",start)
        s=s[:start]+"""            auto words=load(input,j);
            auto index=__m256i(words&(length-1));
            auto packed=(u32x8(_mm256_i32gather_epi32(table.data(),index,4))+(words>>log))^sign;
            using signed_lanes=simd<int32_t,8>;
            auto lo=signed_lanes(packed<<(32-plane_bits))>>(32-plane_bits);
            auto hi=signed_lanes(packed)>>plane_bits;
"""+s[end:]
        name=tag+"-low-table-"+str(log)
        store(name,head+s)
        store(name+"-raw",head+once(s,"    if(!product_check::certified(a,b,answer)) return false;",""))
