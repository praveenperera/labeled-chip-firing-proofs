__global__ void request(U* out,U* n,U order){
    U mask=blockDim.x*blockIdx.x+threadIdx.x;
    if(__popc(mask)!=order || mask>(__brev(mask)>>16))return;
    out[atomicAdd(n,1u)]=mask;
}
