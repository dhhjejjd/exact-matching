using System;
using System.Numerics;
using System.Collections.Generic;
using System.Linq;
// PowerShell 7: Add-Type -Path ./signlower.cs -CompilerOptions '/optimize+'; [LowPTF]::Main()
// Bit j of S marks the Walsh character (-1)^(j dot x). A mask encodes a set.
// Number 6-bit vectors by i+16t+32z. B is the polar form of Q=sum x_{2i}x_{2i+1}.
public static class LowPTF {
 // For the surviving supports, look for a nonnegative integer vector
 // annihilating every signed column. The projection iterations are only
 // a search heuristic. Success requires exact orthogonality at the end.
 static int small, large;
 static bool excluded(ulong support){
  var cols=new List<int[]>();
  for(int j=0;j<64;j++) if(((support>>j)&1)!=0){
   var col=new int[64];
   for(int i=0;i<64;i++)
    col[i]=((pc(i&(i>>1)&21)+pc(i&j))&1)==0 ? 1 : -1;
   cols.Add(col);
  }
  checked {
   long[] y=Enumerable.Repeat(1L<<28,64).ToArray();
   long[] delta=new long[64];
   for(int step=0;step<320;step++){
    Array.Clear(delta,0,64);
    foreach(var col in cols){
     long dot=0;
     for(int i=0;i<64;i++) dot+=col[i]*y[i];
     for(int i=0;i<64;i++) delta[i]+=col[i]*dot;
    }
    for(int i=0;i<64;i++) y[i]=Math.Max(0L,y[i]-(delta[i]>>6));
   }
   long peak=y.Max();
   if(peak==0) return false;
   for(int a=1;a<=2;a++){
    var z=y.Select(t=>(2*a*t+peak)/(2*peak)).ToArray();
    if(z.Min()<0 || z.Max()==0) return false;
    bool okDual=true;
    foreach(var col in cols){
     long dot=0;
     for(int i=0;i<64;i++) dot+=col[i]*z[i];
     if(dot!=0){okDual=false;break;}
    }
    if(okDual){
     if(z.Sum()==12)small++;
     else if(z.Sum()==36)large++;
     else throw new Exception("unexpected certificate mass");
     return true;
    }
   }
   return false;
  }
 }
 static int pc(int m)=> BitOperations.PopCount((uint)m);
 static int ip(int i,int j)=> pc(((i&21)*2 + ((i&42)>>1)) & j)&1;
 static int[] neg=new int[16];
 static ulong[] masks=new ulong[64];
 static bool[] ok=new bool[65536];
 static ushort[][] U=new ushort[16][];
 static List<int>[] reps={new List<int>(),new List<int>()};
 static void init(){
  for(int v=0;v<64;v++) for(int i=0;i<64;i++) if(ip(v,i)==1) masks[v]|=1UL<<i;
  for(int v=0;v<16;v++){
   neg[v]=(int)(masks[v]&65535);
   U[v]=new ushort[65536];
   for(int i=1;i<65536;i++) U[v][i]=(ushort)(U[v][i&(i-1)]|(1<<(BitOperations.TrailingZeroCount(i)^v)));
  }
  // A valid 4-bit mask has >=9 elements, >=3 projected pairs in each hyperplane.
  // U[v] translates a mask by v. R | U[v][R] counts each projected pair twice.
  var seen=new bool[65536];
  for(int m=0;m<65536;m++){
   if(pc(m)<9)continue;
   bool good=true;
   for(int v=1;v<16;v++){
    int r=m|U[v][m];
    if(pc(r&neg[v])<6 || pc(r&~neg[v])<6){good=false;break;}
   }
   if(!good)continue;
   ok[m]=true;
   if(pc(m)>10||seen[m])continue;
   // Orbit reduction under the affine transvections i -> i+v*(B(i,v)+b).
   var stack=new Stack<int>();stack.Push(m);seen[m]=true;
   reps[pc(m)-9].Add(m);
   while(stack.Count>0){
    int s=stack.Pop();
    for(int v=1;v<16;v++){
     int a=s&neg[v], w=(s^a)|U[v][a];
     if(!seen[w]) {seen[w]=true;stack.Push(w);}
     w=U[v][w];
     if(!seen[w]) {seen[w]=true;stack.Push(w);}
    }
   }
  }
  Console.WriteLine("orbits "+reps[0].Count+" "+reps[1].Count);
 }
 // Remaining hyperplanes: test occupancy and distinct pairs after projection.
 static bool final(ulong S,int m){
  for(int v=1;v<32;v++) if(v!=16){
   int t=0,u=0;
   for(ulong T=S;T!=0;T&=T-1){
    int i=BitOperations.TrailingZeroCount(T);
    if((i^v)<i && ((S>>(i^v))&1)==1) continue;
    if(((masks[v]>>i)&1)==0)t++;else u++;
   }
   int count=BitOperations.PopCount(S&masks[v]);
   if(t<9||u<9||count<m||25-count<m)return false;
  }
  return true;
 }
 // A, B are the slices on z=0. Try the other two slices C, D on z=1.
 static int solve(int a,int b,int m){
  // Shear (i,t,z) -> (i+zv,t+B(i,v),z). Minimize (size,mask) of A
  // allowing a further t flip. Swapping C and D is still free via t -> t+z.
  var order=new List<int>();
  var ar=new int[16];
  var br=new int[16];
  for(int v=0;v<16;v++){
   int e=(a^b)&neg[v];
   ar[v]=a^e;br[v]=b^e;
   if(pc(ar[v])<pc(a)||pc(br[v])<pc(a))return 0;
   if((pc(ar[v])==pc(a)&&ar[v]<a)||(pc(br[v])==pc(a)&&br[v]<a))return 0;
   if(v>0)order.Add(v);
  }
  order.Sort((v,w)=>Math.Min(pc(ar[v]),pc(br[v])).CompareTo(Math.Min(pc(ar[w]),pc(br[w]))));
  int[] ord=order.ToArray();
  // For any shear the six pairwise unions must be valid. The corresponding
  // size sums are >=m. Start with v=0 to filter candidates individually.
  var by=new List<int>[17];
  for(int j=0;j<=16;j++)by[j]=new List<int>();
  for(int i=0;i<65536;i++) if(pc(i)+pc(a)>=m && ok[i|a] && ok[i|b])by[pc(i)].Add(i);
  int cnt=0;
  for(int p=m-pc(a);p*2<=25-m;p++){
   int q=25-m-p;
   foreach(int c in by[p]) foreach(int d in by[q]){
    if(p==q&&c>d)continue;
    if(!ok[c|d]) continue;
    bool good=true;
    foreach(int v in ord){
     int e=(c^d)&neg[v];
     int x=U[v][c^e],y=U[v][d^e];
     if(!ok[ar[v]|x]||!ok[ar[v]|y]||!ok[br[v]|x]||!ok[br[v]|y]||
        Math.Min(pc(x),pc(y))+Math.Min(pc(ar[v]),pc(br[v]))<m){good=false;break;}
    }
    if(!good)continue;
    ulong S=(ulong)((long)a | ((long)b<<16) | ((long)c<<32) | ((long)d<<48));
    if(!final(S,m))continue;
    if(BitOperations.PopCount(S)!=25 || !excluded(S))
     throw new Exception("uncovered support "+S.ToString("X16"));
    cnt++;
   }
  }
  return cnt;
 }
 public static void Main(){
  small=large=0;
  reps[0].Clear(); reps[1].Clear();
  init();
  // Minimum hyperplane z=0 contains 9 or 10 points. Its projected mask
  // r has size 9 or 10, and at most one point can appear in both A and B.
  int total=0;
  for(int m=9;m<=10;m++)foreach(int r in reps[0].Concat(m==10?reps[1]:new List<int>())){
   int t=0;
   for(int a=r;;a=(a-1)&r){
    int used=m-pc(r);
    if(2*pc(a)<=m && pc(a)+((25-m)/2)>=m){
     if(used==0)t+=solve(a,r^a,m);
     else for(int u=a;u>0;u&=u-1)t+=solve(a,(r^a)|(u&-u),m);
    }
    if(a==0)break;
   }
   total+=t;
   Console.WriteLine(m+" "+r+" "+t);
  }
  Console.WriteLine("Dual mass 12: "+small+", mass 36: "+large);
  if(total!=222 || small!=204 || large!=18) throw new Exception("unexpected number of survivors");
  Console.WriteLine("All "+total+" survivors excluded by integer witnesses.");
 }
}
