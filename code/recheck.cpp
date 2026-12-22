// Independent checker: walks a de Bruijn-free random text and all (w+k)-mers. usage: recheck w k s < json list
#include <cstdio>
#include <vector>
#include <cstdlib>
#include <random>
#include <set>
int main(int c,char**v){int w=atoi(v[1]),k=atoi(v[2]),s=atoi(v[3]);std::vector<int>f;int ch,x=-1;
 while((ch=getchar())!=EOF){if(ch>='0'&&ch<='9')x=(x<0?0:x)*10+ch-'0';else if(x>=0){f.push_back(x);x=-1;}}
 long M=1;for(int i=0;i<w+k-1;i++)M*=s; if((long)f.size()!=M){puts("BAD SIZE");return 1;}
 for(int a:f)if(a<0||a>=w){puts("BAD RANGE");return 1;}
 long charged=0,bad=0; std::vector<int>d(w+k);
 for(long e=0;e<M*s;e++){long t=e;for(int i=w+k-1;i>=0;i--){d[i]=t%s;t/=s;}long A=0,B=0;for(int i=0;i<w+k-1;i++){A=A*s+d[i];B=B*s+d[i+1];}
  int p=f[A],q=f[B]+1; if(q<p)bad++; if(q!=p)charged++;}
 // particular density on a random text: count distinct selected positions
 std::mt19937_64 g(12345);long N=4000000,h=0,prev=-1,sel=0;
 for(long i=0;i<N+w+k-2;i++){h=(h*s+(long)(g()%s))%M; if(i>=w+k-2){long st=i-(w+k-2);long pos=st+f[h]; if(pos!=prev){sel++;prev=pos;}}}
 printf("w=%d k=%d s=%d charged=%ld/%ld forward_violations=%ld density=%.6f random_text_density=%.6f\n",w,k,s,charged,M*s,bad,(double)charged/(M*s),(double)sel/N);}
