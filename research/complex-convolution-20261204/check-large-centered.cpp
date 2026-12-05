#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <string_view>

struct writer {
    std::array<char,65536> data;
    size_t size=0;
    void flush() {std::fwrite(data.data(),1,size,stdout);size=0;}
    void put(uint32_t x,char separator) {
        if(size+12>=data.size())flush();
        auto end=std::to_chars(data.data()+size,data.data()+data.size(),x).ptr;
        *end++=separator;
        size=end-data.data();
    }
    ~writer() {flush();}
};

int main(int argc,char** argv) {
    if(argc!=3)return 1;
    std::string_view mode=argv[1],format=argv[2];
    if((mode!="alternating" && mode!="impulses") || (format!="input" && format!="answer"))return 2;
    constexpr int n=1<<24;
    constexpr int64_t p=998244353,A=523456789,B=891234567,da=161039,db=156007;
    constexpr int first=n/3+1,second=2*n/3-5;
    writer out;
    if(format=="input") {
        out.put(n,' ');out.put(n,'\n');
        for(int operand=0;operand<2;++operand)for(int i=0;i<n;++i) {
            int factor=mode=="alternating" ? (i%2?-1:1) : (i==(operand?second:first));
            out.put((operand?B:A)+factor*(operand?db:da),i+1==n?'\n':' ');
        }
        return 0;
    }
    for(int k=0;k<2*n-1;++k) {
        int low=std::max(0,k-n+1),high=std::min(n-1,k),t=high-low+1;
        int64_t v;
        if(mode=="alternating") {
            int parity=k%2?-1:1;
            int sum=t%2 ? (low%2?-1:1) : 0;
            v=int64_t(t)*((A*B+parity*da*db)%p)+sum*((parity*A*db+B*da)%p);
        } else {
            v=int64_t(t)*(A*B%p)+(low<=first && first<=high)*(da*B%p)
                +(low<=second && second<=high)*(db*A%p)+(k==first+second)*(da*db%p);
        }
        out.put((v%p+p)%p,k+1==2*n-1?'\n':' ');
    }
}
