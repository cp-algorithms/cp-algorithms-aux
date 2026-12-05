"""Isolate equal low address bits across large FFT arrays while keeping huge-page alignment of each allocation."""
from prepare import work,store
from quarters import once

for tag,source in [("billion","billion-bounded"),("regular","regular-bounded-packed")]:
    original=(work/(source+".cpp")).read_text()
    for name,stride in [("pad",0),("line",1),("odd",17)]:
        marker="        template<class U> struct rebind { using other = spectrum_alloc<U>; };"
        extra="""
        static constexpr size_t page=2u<<20, padding=16*17;
        T* allocate(size_t n) {
            if (n<page/sizeof(T)) return big_alloc<T>::allocate(n);
            static_assert(sizeof(T)==64);
            auto* base=big_alloc<T>::allocate(n+padding);
            static size_t next=0;
            return base+((next++%16)*STRIDE);
        }
        void deallocate(T* ptr,size_t n) noexcept {
            if(n<page/sizeof(T)) return big_alloc<T>::deallocate(ptr,n);
            auto offset=(reinterpret_cast<uintptr_t>(ptr)%page)/sizeof(T);
            big_alloc<T>::deallocate(ptr-offset,n+padding);
        }
"""
        body=once(original,marker,marker+extra.replace("STRIDE",str(stride)))
        store(tag+"-offset-"+name,body)
