// Dynamic programme for the number of admissible sequences s of length m whose graph H(s)
// (rows r_a, columns c_b, edges r_{a_k} c_{b_k}) contains no cycle (Section 6.3 of the paper),
// optionally with the restriction that the value x occurs at most once among the a_k.
// state = (mu, nu, pairing of the vertices of degree one that are the two ends of the same path).
// Counts are accumulated as long double (about 18 significant digits; only quotients are used);
// the exact values for small m agree with acyc_dp.py and with the plain enumeration acyclic_check.py.
// usage: acyc_dp M x      (x = 0: no restriction; M <= 62)
// output: m, count, count/previous count, number of states
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <unordered_map>
using namespace std;
typedef unsigned __int128 u128;
struct Key { u128 mu, nu; uint64_t mt; bool operator==(const Key&o) const { return mu==o.mu && nu==o.nu && mt==o.mt; } };
static inline uint64_t mix(uint64_t x){ x ^= x>>33; x *= 0xff51afd7ed558ccdULL; x ^= x>>33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x>>33; return x; }
struct KH { size_t operator()(const Key&k) const { uint64_t h=mix((uint64_t)k.mu+0x9e3779b97f4a7c15ULL); h=mix(h^(uint64_t)(k.mu>>64)); h=mix(h+(uint64_t)k.nu*0x9e3779b97f4a7c15ULL); h=mix(h^(uint64_t)(k.nu>>64)); h=mix(h^k.mt); return (size_t)h; } };
int main(int argc,char**argv){
    int M=atoi(argv[1]); int capx=atoi(argv[2]);
    if(M>62){ fprintf(stderr,"M too large\n"); return 1; }
    unordered_map<Key,long double,KH> cur, nx;
    cur[Key{0,0,0}] = 1.0L;
    long double prev=1.0L;
    for(int j=0;j<M;j++){
        nx.clear(); nx.reserve(cur.size()*3+16);
        for(auto&kv:cur){
            const Key&k=kv.first; long double cnt=kv.second;
            // decode open ends: rows (id=a) with mu=1 in increasing a, then columns (id=-b) with nu=1 in increasing b
            int ends[40], ne=0;
            for(int a=1;a<=j;a++) if(((k.mu>>(2*(a-1)))&3)==1) ends[ne++]=a;
            for(int b=1;b<=j;b++) if(((k.nu>>(2*(b-1)))&3)==1) ends[ne++]=-b;
            if(ne>16){ fprintf(stderr,"too many open ends\n"); return 1; }
            int par[40]; for(int i=0;i<ne;i++) par[i]=(int)((k.mt>>(4*i))&15);
            for(int a=1;a<=j+1;a++){
                int b=j+2-a;
                int ma=(int)((k.mu>>(2*(a-1)))&3), nb=(int)((k.nu>>(2*(b-1)))&3);
                if(ma>((a==capx)?0:1) || nb>1) continue;
                // new partner structure as list of pairs of ids
                int ia=-1, ib=-1;
                for(int i=0;i<ne;i++){ if(ends[i]==a) ia=i; if(ends[i]==-b) ib=i; }
                if(ma==1 && nb==1 && par[ia]==ib) continue;   // cycle
                int pu[40], pv[40], np=0;
                for(int i=0;i<ne;i++){ int q=par[i]; if(i<q){ if(i==ia||i==ib||q==ia||q==ib) continue; pu[np]=ends[i]; pv[np]=ends[q]; np++; } }
                if(ma==1 && nb==1){ pu[np]=ends[par[ia]]; pv[np]=ends[par[ib]]; np++; }
                else if(ma==1){ pu[np]=ends[par[ia]]; pv[np]=-b; np++; }
                else if(nb==1){ pu[np]=ends[par[ib]]; pv[np]=a; np++; }
                else { pu[np]=a; pv[np]=-b; np++; }
                Key nk; nk.mu = k.mu + ((u128)1<<(2*(a-1))); nk.nu = k.nu + ((u128)1<<(2*(b-1)));
                // canonical order of new open ends
                int e2[40], n2=0;
                for(int aa=1;aa<=j+1;aa++) if(((nk.mu>>(2*(aa-1)))&3)==1) e2[n2++]=aa;
                for(int bb=1;bb<=j+1;bb++) if(((nk.nu>>(2*(bb-1)))&3)==1) e2[n2++]=-bb;
                if(n2!=2*np || n2>16){ fprintf(stderr,"inconsistent open ends %d %d\n", n2, np); return 1; }
                uint64_t mt=0;
                for(int t=0;t<np;t++){
                    int iu=-1, iv=-1;
                    for(int i=0;i<n2;i++){ if(e2[i]==pu[t]) iu=i; if(e2[i]==pv[t]) iv=i; }
                    if(iu<0||iv<0){ fprintf(stderr,"end not found\n"); return 1; }
                    mt |= ((uint64_t)iv)<<(4*iu); mt |= ((uint64_t)iu)<<(4*iv);
                }
                nk.mt=mt;
                nx[nk] += cnt;
            }
        }
        cur.swap(nx);
        long double tot=0; for(auto&kv:cur) tot+=kv.second;
        printf("%d %.10Le %.8Lf %zu\n", j+1, tot, tot/prev, cur.size()); fflush(stdout);
        prev=tot;
    }
    return 0;
}
