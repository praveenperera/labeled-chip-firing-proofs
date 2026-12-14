#include "coords.cuh"
#include <vector>
constexpr U MASK=(1u<<18)-1;
struct Map{
    Key words[MASK+1];
    U flags[MASK+1],counts[137][2],left,right,n,bad;
};
__device__ U locate(const Map*m,Key a){
    U p=hashkey(a)&MASK;
    while(m->words[p]&&m->words[p]!=a)p=(p+1)&MASK;
    return p;
}
__device__ void add(Map*m,Key a,U flag){
    U p=hashkey(a)&MASK;
    for(U r=0;r<1024;r++,p=(p+1)&MASK){
        Key old=atomicCAS(m->words+p,0ULL,a);
        if(!old){m->flags[p]=flag;return;}
        if(old==a){atomicOr(&m->bad,1u);return;}
    }
    atomicOr(&m->bad,2u);
}
__global__ void ingest(Map*m,const Key*keys,const U*flags,U n,const Line*rows,U r){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n){
        Key a=keys[i],b=flip(a);
        if(flags[i]>2)atomicOr(&m->bad,4u);
        add(m,a,flags[i]);if(a!=b)add(m,b,flags[i]);
    }
    if(i<r){
        Key a=0;U seen=0;
        for(int x=0;x<17;x++){
            int c=rows[i].s[4+x];
            int j=c>='a'?c-'a'+9:c-'1';
            if(j<0||j>=17||(seen&(1u<<j))){atomicOr(&m->bad,8u);return;}
            seen|=1u<<j;
            if(j!=8)a|=Key(x&15)<<(4*(j-(j>8)));
        }
        add(m,a,2);
    }
}
// changing a 1 to 0 propagates impossibility upwards
// changing a 1 to 2 propagates a witness downwards
__global__ void propagate(Map*m,const U*before){
    U p=blockDim.x*blockIdx.x+threadIdx.x;
    Key a=m->words[p];if(!a||!before[p])return;
    U x=get(a,center(a),0);
    for(int j=0;j<16;j++){
        U y=get(a,center(a),j+1);
        if(x>y){
            Key b=a,delta=(x^y)&15;
            if(j!=8)b^=delta<<(4*(j-(j>8)));
            if(j+1!=8)b^=delta<<(4*(j+1-(j+1>8)));
            U q=locate(m,b);
            if(!before[q]){
                if(atomicExch(m->flags+p,0u)==2)atomicOr(&m->bad,16u);
            }else if(before[p]==2){
                if(atomicExch(m->flags+q,2u)==0)atomicOr(&m->bad,32u);
            }
        }
        x=y;
    }
}
__global__ void export_sets(Map*m,Key*pending,Line*out){
    U p=blockDim.x*blockIdx.x+threadIdx.x;
    Key a=m->words[p];if(!a||!m->flags[p])return;
    U mid=center(a),seen=0,inv=0;
    Line row;
    for(int j=0;j<17;j++){
        U x=get(a,mid,j);
        if(x>16||(seen&(1u<<x))){atomicOr(&m->bad,64u);return;}
        inv+=__popc(seen>>(x+1));seen|=1u<<x;
        row.s[4+x]="123456789abcdefgh"[j];
    }
    atomicAdd(&m->right,1u);atomicAdd(&m->counts[inv][1],1u);
    if(m->flags[p]==1){
        if(a<=flip(a))pending[atomicAdd(&m->n,1u)]=a;
        return;
    }
    U i=atomicAdd(&m->left,1u);atomicAdd(&m->counts[inv][0],1u);
    row.s[0]='0'+inv/100;row.s[1]='0'+(inv/10)%10;row.s[2]='0'+inv%10;
    row.s[3]='\t';row.s[21]='\n';out[i]=row;
}
__global__ void report(Map*m){
    U i=threadIdx.x;
    if(!i)printf("lower=%u upper=%u open_orbits=%u flags=%u\n",m->left,m->right,m->n,m->bad);
    if(i<137&&m->counts[i][1])printf("inv=%u lower=%u upper=%u\n",i,m->counts[i][0],m->counts[i][1]);
}
template<class T> static int read_array(const char*path,T**device,U*len){
    FILE*f=fopen(path,"rb");if(!f)return 2;
    std::vector<T> host(MAXOUT);
    *len=fread(host.data(),sizeof(T),host.size(),f);
    if(ferror(f)||!feof(f)||fclose(f))return 3;
    CUDA(cudaMalloc(device,host.size()*sizeof(T)));
    CUDA(cudaMemcpy(*device,host.data(),*len*sizeof(T),cudaMemcpyHostToDevice));
    return 0;
}
template<class T> static int save(const char*path,const T*device,U n){
    FILE*f=fopen(path,"wb");if(!f)return 4;
    std::vector<T> host(n);
    if(n)CUDA(cudaMemcpy(host.data(),device,n*sizeof(T),cudaMemcpyDeviceToHost));
    if(fwrite(host.data(),sizeof(T),n,f)!=n||fclose(f))return 5;
    return 0;
}
extern "C" int run_gpu(){
    Key*keys;Line*rows;U *status,n,r,t;
    if(read_array(getenv("LOWER"),&rows,&r)||read_array(getenv("INPUT"),&keys,&n)||
       read_array(getenv("STATUS"),&status,&t)||n!=t||2*n+r>=MAXOUT)return 2;
    Map*m;CUDA(cudaMalloc(&m,sizeof(Map)));CUDA(cudaMemset(m,0,sizeof(Map)));
    ingest<<<(MAXOUT+127)/128,128>>>(m,keys,status,n,rows,r);
    U *before;
    CUDA(cudaMalloc(&before,(MASK+1)*sizeof(U)));
    for(int i=0;i<=136;i++){
        CUDA(cudaMemcpy(before,m->flags,(MASK+1)*sizeof(U),cudaMemcpyDeviceToDevice));
        propagate<<<(MASK+1)/128,128>>>(m,before);
    }
    export_sets<<<(MASK+1)/128,128>>>(m,keys,rows);
    report<<<1,256>>>(m);
    U error;
    CUDA(cudaMemcpy(&error,&m->bad,sizeof(U),cudaMemcpyDeviceToHost));
    if(error)return 3;
    CUDA(cudaMemcpy(&r,&m->left,sizeof(U),cudaMemcpyDeviceToHost));
    CUDA(cudaMemcpy(&n,&m->n,sizeof(U),cudaMemcpyDeviceToHost));
    if(save(getenv("EXPORT"),rows,r)||save(getenv("PENDING"),keys,n))return 4;
    return 0;
}
