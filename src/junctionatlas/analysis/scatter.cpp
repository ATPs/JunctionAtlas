// Validate every source edge before writing compact per-junction slices.
// Cursor limits are source-specific. Input streams for a source are sequential.
#include <cstdint>
using U = uint32_t;
using L = uint64_t;
extern "C" int scatter(U n, const U *sid, const U *rail, const U *reads,
    U first, U span, const U *index, U rails, const U *records,
    L *cursor, const L *limit, U *out) {
    for (U i=0; i<n; i++) {
        U id=sid[i]-first;
        if (id>=span || !index[id] || rail[i]>=rails || !records[rail[i]] || !reads[i]) return 1;
        U row=index[id]-1;
        L pos=cursor[row]++;
        if(pos>=limit[row]) return 2;
        out[2*pos]=records[rail[i]]-1;
        out[2*pos+1]=reads[i];
    }
    return 0;
}
