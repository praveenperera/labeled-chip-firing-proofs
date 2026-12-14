#include "coords.cuh"
#include "gather.cuh"
__global__ void start(Key*front,Stats*stats){
    front[0]=8*ONES;
    stats->count=1;stats->total=1;
}

// within each color keep coordinates in increasing order, so the two
// outgoing particles must be first and last within their respective runs
__global__ void project(const Key*front,U n,Key*tab,U mask,Stats*st,U cuts){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    Key a=front[idx];
    U mid=center(a);
    U next=get(a,mid,0),prev=99;
    Key starts=0;
    bool firstmid=false;
    bool active=false;
    #pragma unroll 1
    for(int j=0;j<17;j++){
        U x=next;
        next=j==16?99:get(a,mid,j+1);
        bool first=x!=prev||(j>0&&((cuts>>(j-1))&1));
        prev=x;
        if(!x||x==16)continue;
        int index=j-(j>8);
        if(next!=x||((cuts>>j)&1)){
            constexpr Key lo=0x7777777777777777ULL;
            Key v=a^(x*ONES);
            Key hits=~(((v&lo)+lo)|v|lo)&starts;
            Key left=x^(x-1),right=x^((x+1)&15);
            Key c=j==8?a:a^(right<<(4*index));
            if(x==mid&&firstmid){put(tab,mask,c,st);active=true;}
            while(hits){
                int i=(__ffsll(hits)-1)>>2;
                hits&=hits-1;
                put(tab,mask,c^(left<<(4*i)),st);active=true;
            }
        }
        if(first){
            if(j==8)firstmid=true;
            else starts|=8ULL<<(4*index);
        }
    }
    if(!active)atomicOr(&st->error,4u);
}

#ifndef AS_KERNELS
#include "request.cuh"
#include "select.cuh"
extern "C" int run_gpu(){
    Key *tab,*front;
    Stats *st,s{};
    CUDA(cudaMalloc(&tab,sizeof(Key)*LIMIT));
    CUDA(cudaMalloc(&front,sizeof(Key)*CAP));
    CUDA(cudaMalloc(&st,sizeof(Stats)));
    if(getenv("ORDER")){
        U* req;U* num;U length;
        CUDA(cudaMalloc(&req,65536*sizeof(U)));
        CUDA(cudaMalloc(&num,sizeof(U)));CUDA(cudaMemset(num,0,sizeof(U)));
        request<<<256,256>>>(req,num,atoi(getenv("ORDER")));
        U* ids=new U[65536];
        CUDA(cudaMemcpy(&length,num,sizeof(U),cudaMemcpyDeviceToHost));
        CUDA(cudaMemcpy(ids,req,length*sizeof(U),cudaMemcpyDeviceToHost));
        FILE* out=fopen(getenv("LIST"),"w");if(!out)return 1;
        for(U i=0;i<length;i++)fprintf(out,"%04x\n",ids[i]);
        if(fclose(out))return 1;
    }
    if(getenv("PRIORITIZE")){
        FILE* file=fopen(getenv("PRIORITIZE"),"r");if(!file)return 3;
        U host[65536],n=0;while(n<65536&&fscanf(file,"%x",host+n)==1)++n;fclose(file);
        U *in,*out;CUDA(cudaMalloc(&in,n*sizeof(U)));CUDA(cudaMalloc(&out,n*sizeof(U)));
        CUDA(cudaMemcpy(in,host,n*sizeof(U),cudaMemcpyHostToDevice));
        select_masks<<<(n+127)/128,128>>>(in,n,out,atoi(getenv("WIDTH")));
        CUDA(cudaMemcpy(host,out,n*sizeof(U),cudaMemcpyDeviceToHost));
        file=fopen(getenv("LIST"),"w");if(!file)return 3;
        for(U j=0;j<n&&host[j];j++)fprintf(file,"%04x\n",host[j]);
        fclose(file);
    }
    auto since=std::chrono::steady_clock::now();
    const char* path=getenv("LIST");
    if(!path)return 1;
    FILE* list=fopen(path,"r"); if(!list)return 1;
    U cuts;
    while(fscanf(list,"%x",&cuts)==1){
        if(getenv("BUDGET")&&std::chrono::duration<double>(std::chrono::steady_clock::now()-since).count()>atoi(getenv("BUDGET")))break;
        char existing[128];snprintf(existing,sizeof(existing),"color-%04x.bin",cuts);
        if(FILE* old=fopen(existing,"rb")){fclose(old);continue;}
        auto begin=std::chrono::steady_clock::now();
        auto secs=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};
        CUDA(cudaMemset(st,0,sizeof(Stats)));
        start<<<1,1>>>(front,st);
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        bool valid=true;
        for(int k=1;k<=204;k++){
            U size=1u<<14;
            while(size<LIMIT && size<4ULL*s.count)size*=2;
            CUDA(cudaMemset(tab,0,sizeof(Key)*size));
            CUDA(cudaMemset(st,0,2*sizeof(U)));
            project<<<(s.count+127)/128,128>>>(front,s.count,tab,size-1,st,cuts);
            CUDA(cudaGetLastError());
            gather<<<size/256,256>>>(tab,size,front,st);
            CUDA(cudaGetLastError());
            CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
            if(s.error||!s.count){
                fprintf(stderr,"stopped cuts=%04x layer=%d flags=%u time=%.3f\n",cuts,k,s.error,secs());
                valid=false;break;
            }
            if(k%10==0||k==204){printf("%04x,%d,%u,%.6f\n",cuts,k,s.count,secs());fflush(stdout);}
        }
        if(!valid)continue;
        Key* host=new Key[s.count];
        CUDA(cudaMemcpy(host,front,s.count*sizeof(Key),cudaMemcpyDeviceToHost));
        char name[128];snprintf(name,sizeof(name),"color-%04x.bin",cuts);
        FILE* f=fopen("color.partial","wb");
        if(!f||fwrite(host,sizeof(Key),s.count,f)!=s.count||fclose(f)||rename("color.partial",name))return 3;
        delete[]host;
    }
    return 0;
}

#endif
