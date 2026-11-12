// dev-only read simulator: sim out_prefix total_bases refs...
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
  string pre=argv[1]; double tot=atof(argv[2]); vector<string> g; 
  for(int i=3;i<argc;i++){ifstream f(argv[i]);string l,s;while(getline(f,l)){if(l[0]=='>'){if(!s.empty()){}continue;}s+=l;} g.push_back(s);}
  mt19937_64 rng(7); int n=g.size(); vector<double> ab(n); double sum=0;
  for(int i=0;i<n;i++){ab[i]=pow(3.0,i%5)*(1+i)*g[i].size(); sum+=ab[i];} // uneven
  FILE*f1=fopen((pre+"_1.fq").c_str(),"w"),*f2=fopen((pre+"_2.fq").c_str(),"w");
  const char*B="ACGT"; string q(151,'I'); long id=0;
  for(int i=0;i<n;i++){ long np=(long)(tot*ab[i]/sum/302); fprintf(stderr,"g%d cov %.1f\n",i,np*302.0/g[i].size());
    uniform_int_distribution<long> P(0,g[i].size()-600); normal_distribution<double> ins(400,40); uniform_real_distribution<double> U(0,1);
    for(long r=0;r<np;r++){ long p=P(rng); int L=max(160,(int)ins(rng)); string fr=g[i].substr(p,L);
      if(rng()&1){reverse(fr.begin(),fr.end()); for(char&c:fr) c=c=='A'?'T':c=='C'?'G':c=='G'?'C':c=='T'?'A':'N';}
      string a=fr.substr(0,151), b=fr.substr(fr.size()-151); reverse(b.begin(),b.end()); for(char&c:b) c=c=='A'?'T':c=='C'?'G':c=='G'?'C':c=='T'?'A':'N';
      for(int j=0;j<151;j++){ double e=0.001+0.004*j/151.0; if(U(rng)<e)a[j]=B[rng()&3]; if(U(rng)<e*1.5)b[j]=B[rng()&3];}
      fprintf(f1,"@r%ld/1\n%s\n+\n%s\n",id,a.c_str(),q.c_str()); fprintf(f2,"@r%ld/2\n%s\n+\n%s\n",id,b.c_str(),q.c_str()); id++; }}
}
