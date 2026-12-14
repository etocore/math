// Lean4export 3.1.0, minified NDJSON as released by MIT. A witness finder, not a checker.
// Emits direct expression constants (including explicit arguments) from values of def/thm/opaque.
// No top-level declaration types, inductive/recursor expansion, or reduction. IDs are cheap to traverse.
#include <bits/stdc++.h>
using namespace std;
using U = uint32_t;
constexpr U tag=1u<<31, no=0xffffffff;
struct Expr{U l=no,r=no,extra=no;};
vector<Expr> es;
vector<string> ns(1);
vector<U> seen,mark,todo;
U serial=0;
char *s=nullptr;
void fail(){cerr<<"Could not parse "<<string(s).substr(0,250)<<endl;exit(2);}
U field(const char* k){
 auto a=strstr(s,k); if(!a) fail();a+=strlen(k);
 U out;auto result=from_chars(a,a+strspn(a,"0123456789"),out);
 if(result.ec!=errc() || out>=tag)fail();
 return out;
}
void emit(U root,U name){
 ++serial;
 if(name>=ns.size())fail();
 cout<<ns[name];
 todo.push_back(root);
 while(!todo.empty()){
  U id=todo.back();todo.pop_back();
  if(id==no)continue;
  if(id&tag){U i=id^tag; if(i>=ns.size())fail(); if(mark[i]!=serial){cout<<'\t'<<ns[i];mark[i]=serial;} continue;}
  if(id>=es.size())fail();
  if(seen[id]==serial)continue;
  seen[id]=serial;
  auto e=es[id]; if(e.l!=no)todo.push_back(e.l); if(e.r!=no)todo.push_back(e.r); if(e.extra!=no)todo.push_back(e.extra);
 }
 cout<<'\n';
}
int main(){
 ios::sync_with_stdio(false);
 size_t cap=0;
 mark.push_back(0); es.reserve(80000000); seen.reserve(80000000);
 while(getline(&s,&cap,stdin)>0){
  string_view row(s);
  if(row.starts_with("{\"in\":")){
   U id=field("\"in\":"),p=field("\"pre\":"); if(id!=ns.size()||p>=id)fail();
   string suffix;
   char* a=strstr(s,"\"str\":\"");
   if(a){a+=7;char *b=strrchr(a,'"');if(!b)fail();suffix.assign(a,b-a);}
   else {a=strstr(s,"\"i\":"); if(!a)fail(); a+=4; suffix.assign(a,strspn(a,"0123456789"));}
   ns.push_back(ns[p]+(p?".":"")+suffix);mark.push_back(0);continue;
  }
  if(row.starts_with("{\"il\":")||row.starts_with("{\"meta\":"))continue;
  if(row.starts_with("{\"def\":")||row.starts_with("{\"thm\":")||row.starts_with("{\"opaque\":")){
    emit(field("\"value\":"),field("\"name\":"));continue;}
  if(row.starts_with("{\"axiom\":")||row.starts_with("{\"quot\":")||row.starts_with("{\"inductive\":"))continue;
  U id=field("\"ie\":");if(id!=es.size())fail();
  Expr e;
  if(row.starts_with("{\"app\":"))e={field("\"fn\":"),field("\"arg\":")};
  else if(row.starts_with("{\"const\":"))e={tag|field("\"name\":")};
  else if(row.starts_with("{\"forallE\":")||strstr(s,"\"lam\":"))e={field("\"type\":"),field("\"body\":")};
  else if(strstr(s,"\"letE\":"))e={field("\"type\":"),field("\"body\":"),field("\"value\":")};
  else if(strstr(s,"\"proj\":"))e={field("\"struct\":")};
  else if(!strstr(s,"\"sort\":")&&!strstr(s,"\"bvar\":")&&!strstr(s,"\"natVal\":")&&!strstr(s,"\"strVal\":"))fail();
  es.push_back(e);seen.push_back(0);
 }
 cerr<<es.size()<<" expressions, "<<ns.size()<<" names including root, "<<serial<<" values"<<endl;
}
