#define FRONT_CAP (1u<<26)
#define AS_KERNELS
#include "color.cu"
#include <vector>
#include "request.cuh"

constexpr U BOOK=(1u<<30)-1;
constexpr U ROOMS=1u<<28;
constexpr U WIDTH=1u<<26;
constexpr U LIVE=15000000;
__device__ Key orbit(Key a){return min(a,flip(a));}
__device__ bool lookup(const Key*tab,U mask,Key value){
    U p=hashkey(value)&mask;
    for(int r=0;r<1024;r++,p=(p+1)&mask){
        Key k=tab[p];
        if(!k)return false;
        if(k==value)return true;
    }
    return false;
}
__global__ void record(const Key*in,U n,Key*book,Stats*st){
    U id=blockDim.x*blockIdx.x+threadIdx.x;
    if(id>=n)return;
    Key a=orbit(in[id]);
    U p=hashkey(a)&BOOK;
    for(int r=0;r<1024;r++,p=(p+1)&BOOK){
        Key old=atomicCAS(book+p,0ULL,a);
        if(!old){atomicAdd(&st->outputs,1u);return;}
        if(old==a)return;
    }
    atomicOr(&st->error,32u);
}
__device__ U breaks(Key a){
    U m=0,mid=center(a),prev=0;
    for(int j=0;j<17;j++){
        U x=get(a,mid,j);
        if(x<prev)m|=1u<<(j-1);
        prev=x;
    }
    return m;
}
__device__ Key sorted_in(Key a,U mask){
    U mid=center(a);
    U x[17];
    int first=0;
    for(int j=0;j<17;j++){
        U v=get(a,mid,j);
        int k=j;
        while(k>first&&x[k-1]>v){x[k]=x[k-1];k--;}
        x[k]=v;
        if(mask&(1u<<j))first=j+1;
    }
    Key v=0;
    for(int j=0;j<17;j++)if(j!=8)v|=Key(x[j]&15)<<(4*(j-(j>8)));
    return orbit(v);
}
__device__ bool viable(Key a,const Key*book,int order){
    U cuts=breaks(a);
    if(__popc(cuts)<=order)return false;
    for(U s=cuts;s;s=(s-1)&cuts)
        if(__popc(s)==order&&!lookup(book,BOOK,sorted_in(a,s)))return false;
    return true;
}
// at a fixed cut set choose the last left chip and first right chip
// within each sorted color so the reverse move preserves the sorting
template<bool forward>
__global__ void parents(const Key*input,U n,Key*tab,U mask,Stats*st,
                        const Key*book,const Key*yes,const Key*open,U oldMask,
                        Key*maybe,U*result,U*hit){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    Key a=input[idx];U mid=center(a),status=forward?hit[idx]:0;
    for(int i=0;i<16&&status!=2;i++){
        U x=get(a,mid,i);
        if(x>=15||x==get(a,mid,i+1))continue;
        U prev=x;
        for(int j=i+1;j<17;j++){
            U y=get(a,mid,j);
            bool match=y==x+2&&prev!=y;
            prev=y;
            if(!match)continue;
            Key b=a;
            if(i!=8)b^=Key((x^(x+1))&15)<<(4*(i-(i>8)));
            if(j!=8)b^=Key((y^(y-1))&15)<<(4*(j-(j>8)));
            b=orbit(b);
            if constexpr(forward){
                if(lookup(yes,oldMask,b)){status=2;break;}
                if(lookup(open,oldMask,b))status=1;
            }else{
                if(lookup(book,BOOK,b)){status=2;break;}
                put(tab,mask,b,st);
            }
        }
        if(status==2)break;
    }
    if constexpr(forward){
        if(status==2)put(tab,mask,a,st);
        if(status==1)put(maybe,mask,a,st);
        if(result)result[idx]=status;
    }else hit[idx]=status;
}
__global__ void retain(const Key*tab,U size,Key*front,const Key*book,Stats*st,int order){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=size)return;
    Key a=tab[idx];
    if(!a||!viable(a,book,order))return;
    U p=atomicAdd(&st->count,1u);
    if(p>=WIDTH)atomicOr(&st->error,64u);else front[p]=a;
}
__global__ void insert(const Key*src,U n,Key*tab,U mask,Stats*st){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx<n)put(tab,mask,src[idx],st);
}
__global__ void report(const Key*src,U n,const U*status,Stats*st){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    Key a=src[idx];
    U weight=a==flip(a)?1:2;
    atomicAdd(&st->hist[status[idx]],(Key)weight);
}
static U table_size(U n,U ratio){
    U k=1u<<14;
    while(k<ROOMS&&k<1ULL*n*ratio)k*=2;
    return k;
}
extern "C" int run_gpu(){
    auto starttime=std::chrono::steady_clock::now();
    auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-starttime).count();};
    Key *book,*tab,*front;
    Stats *st,s{};
    CUDA(cudaMalloc(&book,8ULL*(BOOK+1)));CUDA(cudaMemset(book,0,8ULL*(BOOK+1)));
    CUDA(cudaMalloc(&tab,8ULL*ROOMS));CUDA(cudaMalloc(&front,8ULL*WIDTH));
    CUDA(cudaMalloc(&st,sizeof(Stats)));CUDA(cudaMemset(st,0,sizeof(Stats)));
    U *req,*num,ncuts;
    CUDA(cudaMalloc(&req,65536*sizeof(U)));CUDA(cudaMalloc(&num,sizeof(U)));
    CUDA(cudaMemset(num,0,sizeof(U)));
    int order=atoi(getenv("ORDER")),stop=atoi(getenv("STOP"));
    if(order<1||order>3||stop<1||stop>203)return 5;
    request<<<256,256>>>(req,num,order);
    std::vector<U> masks(65536);CUDA(cudaMemcpy(&ncuts,num,sizeof(U),cudaMemcpyDeviceToHost));
    CUDA(cudaMemcpy(masks.data(),req,ncuts*sizeof(U),cudaMemcpyDeviceToHost));
    auto fill=[&](int low,int high)->int{
    CUDA(cudaMemset(st,0,sizeof(Stats)));CUDA(cudaMemset(book,0,8ULL*(BOOK+1)));
    for(U id=0;id<ncuts;id++){
        start<<<1,1>>>(front,st);
        U n=1;
        for(int k=1;k<=high;k++){
            U size=table_size(n,4);
            CUDA(cudaMemset(tab,0,8ULL*size));CUDA(cudaMemset(st,0,2*sizeof(U)));
            project<<<(n+127)/128,128>>>(front,n,tab,size-1,st,masks[id]);
            gather<<<size/256,256>>>(tab,size,front,st);
            CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
            if(s.error||!s.count||s.count>WIDTH){fprintf(stderr,"projection %x layer %d flags %u count %u\n",masks[id],k,s.error,s.count);return 2;}
            n=s.count;
            if(k>=low)record<<<(n+127)/128,128>>>(front,n,book,st);
        }
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        if(s.error){fprintf(stderr,"book %u at %x flags %u\n",s.outputs,masks[id],s.error);return 3;}
        if(id+1==ncuts){printf("book %u/%u distinct=%u t=%.3f\n",id+1,ncuts,s.outputs,sec());fflush(stdout);}
    }
    return 0;
    };
    std::vector<Key> layers[205];
    std::vector<U> hits[205];U*hit;CUDA(cudaMalloc(&hit,4ULL*LIVE));
    auto& pending=layers[204];
    pending.resize(MAXOUT);
    FILE* f=fopen(getenv("INPUT"),"rb");if(!f)return 6;
    U n=fread(pending.data(),sizeof(Key),MAXOUT,f);
    if(!n||ferror(f)||!feof(f)||fclose(f))return 7;
    pending.resize(n);
    CUDA(cudaMemcpy(front,pending.data(),8ULL*n,cudaMemcpyHostToDevice));
    int k=204,low=204;
    for(;k>stop&&n&&n<LIVE;k--){
        if(k==low){
            low=k==204?130:k>112?k-12:k>35?k-6:1;
            if(low<stop)low=stop;
            printf("chunk %d..%d\n",low,k-1);fflush(stdout);
            if(fill(low,k-1))return 11;
            CUDA(cudaMemcpy(front,layers[k].data(),8ULL*n,cudaMemcpyHostToDevice));
        }
        U size=table_size(n,50);
        CUDA(cudaMemset(tab,0,8ULL*size));CUDA(cudaMemset(st,0,sizeof(Stats)));
        parents<false><<<(n+127)/128,128>>>(front,n,tab,size-1,st,book,nullptr,nullptr,0,nullptr,nullptr,hit);
        retain<<<size/256,256>>>(tab,size,front,book,st,order);
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        if(s.error||s.count>LIVE){
            fprintf(stderr,"bounded stop at layer %d flags %u count %u\n",k,s.error,s.count);
            break;
        }
        hits[k].resize(n);CUDA(cudaMemcpy(hits[k].data(),hit,n*4ULL,cudaMemcpyDeviceToHost));
        n=s.count;
        printf("layer %d open=%u t=%.3f\n",k-1,n,sec());fflush(stdout);
        layers[k-1].resize(n);
        if(n)CUDA(cudaMemcpy(layers[k-1].data(),front,8ULL*n,cudaMemcpyDeviceToHost));
    }
    if(k==204)return 8;
    Key *yes,*open,*maybe;
    CUDA(cudaMalloc(&yes,8ULL*ROOMS));CUDA(cudaMalloc(&open,8ULL*ROOMS));CUDA(cudaMalloc(&maybe,8ULL*ROOMS));
    U *out;CUDA(cudaMalloc(&out,MAXOUT*sizeof(U)));
    U size=table_size(n,4);
    CUDA(cudaMemset(st,0,sizeof(Stats)));CUDA(cudaMemset(yes,0,8ULL*size));CUDA(cudaMemset(open,0,8ULL*size));
    if(n){
        CUDA(cudaMemcpy(front,layers[k].data(),8ULL*n,cudaMemcpyHostToDevice));
        insert<<<(n+127)/128,128>>>(front,n,open,size-1,st);
    }
    for(++k;k<=204;k++){
        n=layers[k].size();
        U next=table_size(n,4);
        CUDA(cudaMemset(tab,0,8ULL*next));CUDA(cudaMemset(maybe,0,8ULL*next));
        CUDA(cudaMemcpy(front,layers[k].data(),8ULL*n,cudaMemcpyHostToDevice));
        CUDA(cudaMemcpy(hit,hits[k].data(),4ULL*n,cudaMemcpyHostToDevice));
        parents<true><<<(n+127)/128,128>>>(front,n,tab,next-1,st,book,yes,open,size-1,maybe,k==204?out:nullptr,hit);
        size=next;std::swap(yes,tab);std::swap(open,maybe);
    }
    report<<<(n+127)/128,128>>>(front,n,out,st);
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    if(s.error){fprintf(stderr,"forward flags=%u\n",s.error);return 9;}
    printf("rejected=%llu unknown=%llu proven=%llu t=%.3f\n",s.hist[0],s.hist[1],s.hist[2],sec());
    std::vector<U> values(n);
    CUDA(cudaMemcpy(values.data(),out,n*sizeof(U),cudaMemcpyDeviceToHost));
    f=fopen(getenv("OUTPUT"),"wb");
    if(!f||fwrite(values.data(),sizeof(U),n,f)!=n||fclose(f))return 10;
    return 0;
}
