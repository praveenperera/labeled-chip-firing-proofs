// inserting an idle center label next to a smaller symbol on its left
// or a larger symbol on its right is dominated by sliding across that symbol
__global__ void release_pair(const Key* seeds,U n,Key*tab,U mask,Stats* st){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n)return;
    Key src=seeds[i];
    U gaps=0;
    int prev=9;
    for(int x=0;x<16;x++){
        int y=x==15?0:1+((src>>(4*x))&15);
        if(y==8)continue;
        if(y<8&&prev>8)gaps|=1u<<x;
        prev=y;
    }
    for(U p=gaps;p;p&=p-1){
        int first=__ffs(p)-1;
        for(U q=p;q;q&=q-1){
            int second=__ffs(q)-1;
            Key a=0;
            #pragma unroll
            for(int j=0;j<17;j++){
                if(j==8)continue;
                int source=j-(j>first)-(j>second+1);
                U x=(j==first||j==second+1)?8:1+((src>>(4*source))&15);
                a|=Key(x)<<(4*(j-(j>8)));
            }
            put(tab,mask,min(a,flip(a)),st);
        }
    }
}
__global__ void previous(const Line* input,U n,Key*tab,U mask,Stats*st){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n)return;
    Key a=0;
    U seen=0;
    for(int x=0;x<17;x++){
        int c=input[i].s[4+x];
        int l=c>='a'?c-'a'+9:c-'1';
        if(l<0||l>=17||(seen&(1u<<l))){atomicOr(&st->error,128u);return;}
        seen|=1u<<l;
        if(l!=8)a|=Key(x&15)<<(4*(l-(l>8)));
    }
    put(tab,mask,min(a,flip(a)),st);
}
static int seed_layer(Key*tab,Key*front,Stats*st,int depth){
    char path[128];snprintf(path,sizeof(path),"seed15-%d.bin",depth);
    FILE* f=fopen(path,"rb");if(!f)return 8;
    fseek(f,0,SEEK_END);
    long bytes=ftell(f);rewind(f);
    if(bytes<=0||bytes%sizeof(Key)||bytes>CAP*sizeof(Key))return 9;
    U n=bytes/sizeof(Key);
    Key* host=new Key[n];
    if(fread(host,sizeof(Key),n,f)!=n||fclose(f))return 10;
    CUDA(cudaMemcpy(front,host,bytes,cudaMemcpyHostToDevice));
    delete[] host;
    CUDA(cudaMemset(tab,0,sizeof(Key)*LIMIT));
    release_pair<<<(n+127)/128,128>>>(front,n,tab,LIMIT-1,st);
    gather<<<LIMIT/256,256>>>(tab,LIMIT,front,st,true);
    sum<<<1,1>>>(st);
    return 0;
}
