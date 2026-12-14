struct Input {char s[20];};
__global__ void inject(const Input* input,U len,Key*tab,U mask,Stats*st){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=len*136)return;
    int rank=i%136,u=0;
    while(rank>=16-u){rank-=16-u;++u;}
    int v=rank+u+1;
    Key k=0;U seen=0;
    for(int x=1;x<=15;x++){
        int c=input[i/136].s[3+x];
        int l=c>='a'?c-'a'+9:c-'1';
        if(l<0||l>=15||(seen&(1u<<l))){atomicOr(&st->error,128u);return;}
        seen|=1u<<l;
        if(l>=u)++l;
        if(l>=v)++l;
        if(l!=8)k|=Key(x)<<(4*(l-(l>8)));
    }
    if(u!=8)k|=8ULL<<(4*(u-(u>8)));
    if(v!=8)k|=8ULL<<(4*(v-(v>8)));
    put(tab,mask,min(k,flip(k)),st);
}

struct Small {char s[18];};
__global__ void inject4(const Small* input,U len,Key*tab,U mask,Stats*st){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=len*2380)return;
    int rank=i%2380;
    U missing=0;
    for(int bit=16, need=4;need;bit--){
        int count=1;
        for(int k=0;k<need;k++)count=count*(bit-k)/(k+1);
        if(rank>=count){rank-=count;--need;missing|=1u<<bit;}
    }
    Key k=0; U seen=0;
    for(int x=2;x<=14;x++){
        int c=input[i/2380].s[2+x];
        int l=c>='a'?c-'a'+9:c-'1';
        if(l<0||l>=13||(seen&(1u<<l))){atomicOr(&st->error,128u);return;}
        seen|=1u<<l;
        U bits=missing;
        while(bits){int b=__ffs(bits)-1;bits&=bits-1;if(l>=b)++l;}
        if(l!=8)k|=Key(x)<<(4*(l-(l>8)));
    }
    while(missing){
        int b=__ffs(missing)-1;missing&=missing-1;
        if(b!=8)k|=8ULL<<(4*(b-(b>8)));
    }
    put(tab,mask,min(k,flip(k)),st);
}

template<class T> static T* load_rows(const char* name,U* count){
    T* host=new T[MAXOUT];
    FILE* file=fopen(name,"rb");
    if(!file)exit(4);
    *count=fread(host,sizeof(T),MAXOUT,file);
    if(!*count||!feof(file)||ferror(file))exit(5);
    fclose(file);
    T* input;
    if(cudaMalloc(&input,sizeof(T)*(*count))!=cudaSuccess)exit(6);
    if(cudaMemcpy(input,host,sizeof(T)*(*count),cudaMemcpyHostToDevice)!=cudaSuccess)exit(7);
    delete[] host;
    return input;
}
