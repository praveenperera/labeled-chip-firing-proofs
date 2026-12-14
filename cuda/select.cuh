__global__ void select_masks(const U* masks,U n,U* out,U order){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    U x=masks[idx],rank=0;
    auto score=[=](U m){
        U value=0,base=0;
        for(int j=0;j<17;j++){
            if((m>>j)&1||j==16){
                U len=j+1-base;
                value+=len*len;base=j+1;
            }
        }
        return __popc(m)==order?value:0u;
    };
    U s=score(x);
    for(U i=0;i<n;i++){
        U y=score(masks[i]);
        if(y>s||(y==s&&i<idx))rank++;
    }
    out[rank]=s?x:0;
}
