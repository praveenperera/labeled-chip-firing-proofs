__global__ void gather(const Key *tab,U size,Key* front,Stats* stats,bool prune=false){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=size)return;
    Key a=tab[i];
#ifdef REDUCE
    if(prune&&a&&dominated(a,tab,size-1))a=0;
#endif
    U present=__ballot_sync(0xffffffffu,a!=0);
    if(!present)return;
    U fixed=__ballot_sync(0xffffffffu,a!=0 && a==flip(a));
    U base=0,lane=i&31;
    if(lane==0){
        base=atomicAdd(&stats->count,__popc(present));
        if(fixed)atomicAdd(&stats->fixed,__popc(fixed));
    }
    base=__shfl_sync(0xffffffffu,base,0);
    if(a){
        U dest=base+__popc(present&((1u<<lane)-1));
        if(dest>=CAP)atomicOr(&stats->error,8u);
        else front[dest]=a;
    }
}
__global__ void sum(Stats*stats){
    stats->total+=2ULL*stats->count-stats->fixed;
    if(!stats->count)stats->error|=16;
}
