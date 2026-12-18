#include <stdint.h>
// Packed sparse edges contain a dense registry id followed by a positive count.
extern "C" int sum_library(uint64_t n, uint32_t records, const uint32_t* edges,
                            uint64_t* reads, uint32_t* observations){
    for(uint64_t i=0;i<n;i++){
        uint32_t r=edges[2*i],x=edges[2*i+1];
        if(r>=records || !x) return 1;
        reads[r]+=x;
        observations[r]++;
    }
    return 0;
}
