"""Keep anonymous zero-filled spectra and test alignment and first writes separately."""
from prepare import here,store
from quarters import once

s=(here/"gaussian-interval.cpp").read_text()
mark="        using big_alloc<T>::big_alloc;\n        template<class U> struct rebind { using other = spectrum_alloc<U>; };"
for name,align,touch in [("aligned",True,False),("touch",False,True),("aligned-touch",True,True)]:
    # Limit the experiment to spectra of at least 64 MiB.
    body="""        static constexpr size_t huge=2u<<20;
        [[nodiscard]] T* allocate(size_t n) {
            size_t bytes=n*sizeof(T);
            if(bytes<(1u<<26))return big_alloc<T>::allocate(n);
            T* address;
"""
    if align:
        body+="""            const size_t page=static_cast<size_t>(::sysconf(_SC_PAGESIZE));
            const size_t mapped=(bytes+page-1)/page*page;
            void* raw=::mmap(nullptr,mapped+huge,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
            if(raw==MAP_FAILED)throw std::bad_alloc();
            const uintptr_t start=reinterpret_cast<uintptr_t>(raw);
            const size_t prefix=(-start)&(huge-1);
            address=reinterpret_cast<T*>(start+prefix);
            if(prefix)::munmap(raw,prefix);
            ::munmap(reinterpret_cast<char*>(address)+mapped,huge-prefix);
            ::madvise(address,mapped,MADV_HUGEPAGE);
"""
    else:
        body+="            address=big_alloc<T>::allocate(n);\n"
    if touch:
        body+="""            auto* first=reinterpret_cast<volatile unsigned char*>(address);
            const uintptr_t start_address=reinterpret_cast<uintptr_t>(address);
            first[0]=0;
            for(size_t offset=huge-(start_address&(huge-1));offset<bytes;offset+=huge)first[offset]=0;
"""
    body+="""            return address;
        }
"""
    # big_alloc already uses munmap for this range. The encompassing mapping
    # was trimmed to the system-page rounding of exactly the same byte count.
    code=once(s,mark,mark+"\n"+body)
    code=once(code,"#  include <sys/mman.h>","#  include <sys/mman.h>\n#  include <unistd.h>")
    store("gaussian-pages-"+name,code)
