// Optional exact finite-field accelerator for compute_even_quotient.py.
// Packed exponents use 7 bits and stay below 64; the largest key has 105 bits.
#include <algorithm>
#include <cstdint>
#include <functional>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

using Key = unsigned __int128;
struct Term { uint64_t lo, hi; int64_t coefficient; };
struct Hash {
  size_t operator()(Key x) const {
    uint64_t a = uint64_t(x), b = uint64_t(x >> 64);
    return size_t(a ^ (b + 0x9e3779b97f4a7c15ULL + (a << 6) + (a >> 2)));
  }
};
using Poly = std::unordered_map<Key, int64_t, Hash>;
Key key(const Term& t) { return Key(t.lo) | (Key(t.hi) << 64); }
Term term(Key m, int64_t c) { return {uint64_t(m), uint64_t(m >> 64), c}; }
int64_t residue(int64_t c, int64_t p) { c %= p; return c < 0 ? c+p : c; }
int64_t inverse(int64_t c, int64_t p) {
  int64_t out=1, e=p-2;
  while(e) { if(e&1) out=out*c%p; c=c*c%p; e>>=1; }
  return out;
}
Poly unpack(const Term* input, size_t n, int64_t p) {
  Poly out;
  for(size_t i=0;i<n;i++) {
    const Key m=key(input[i]);
    const int64_t c=residue(out[m]+input[i].coefficient,p);
    if(c) out[m]=c; else out.erase(m);
  }
  return out;
}
struct Rule { Key lead; std::vector<std::pair<Key,int64_t>> tail; };
struct Quotient {
  int64_t p;
  Key mask=0;
  std::vector<Rule> rules;
  std::vector<Term> output;
  explicit Quotient(int64_t prime):p(prime) {
    for(int i=0;i<15;i++) mask |= Key(64)<<(7*i);
  }
  void normal(Poly work) {
    std::priority_queue<Key,std::vector<Key>,std::greater<Key>> heap;
    for(const auto& item:work) heap.push(item.first);
    output.clear();
    while(!heap.empty()) {
      const Key m=heap.top(); heap.pop();
      auto current=work.find(m);
      if(current==work.end()) continue;
      const int64_t c=current->second;
      work.erase(current);
      bool reduced=false;
      for(const Rule& rule:rules) {
        if((((m|mask)-rule.lead)&mask)!=mask) continue;
        const Key shift=m-rule.lead;
        for(const auto& item:rule.tail) {
          const Key next=item.first+shift;
          auto found=work.find(next);
          const int64_t old=found==work.end()?0:found->second;
          const int64_t value=residue(old-c*item.second,p);
          if(value) {
            if(!old) heap.push(next);
            work[next]=value;
          } else if(old) work.erase(next);
        }
        reduced=true; break;
      }
      if(!reduced) output.push_back(term(m,c));
    }
  }
};
struct Rank {
  int64_t p;
  std::unordered_map<Key,std::vector<std::pair<Key,int64_t>>,Hash> rows;
  explicit Rank(int64_t prime):p(prime) {}
};
using Coordinates = std::unordered_map<uint64_t,int64_t>;
struct CoordinateRow {
  std::vector<std::pair<Key,int64_t>> polynomial;
  std::vector<std::pair<uint64_t,int64_t>> image;
};
struct CoordinateEchelon {
  int64_t p;
  std::unordered_map<Key,CoordinateRow,Hash> rows;
  std::vector<Term> output;
  explicit CoordinateEchelon(int64_t prime):p(prime) {}
  void save(const Coordinates& image) {
    output.clear();
    for(const auto& item:image) output.push_back({item.first,0,item.second});
  }
};
void subtract(Poly& value,const std::vector<std::pair<Key,int64_t>>& row,int64_t scalar,int64_t p) {
  for(const auto& item:row) {
    auto found=value.find(item.first);
    const int64_t old=found==value.end()?0:found->second;
    const int64_t next=residue(old-scalar*item.second,p);
    if(next) value[item.first]=next; else if(old) value.erase(item.first);
  }
}
void subtract(Coordinates& image,const std::vector<std::pair<uint64_t,int64_t>>& row,int64_t scalar,int64_t p) {
  for(const auto& item:row) {
    auto found=image.find(item.first);
    const int64_t old=found==image.end()?0:found->second;
    const int64_t next=residue(old-scalar*item.second,p);
    if(next) image[item.first]=next; else if(old) image.erase(item.first);
  }
}

extern "C" {
void* e14_quotient_new(int64_t p) { return new Quotient(p); }
void e14_quotient_delete(void* ptr) { delete static_cast<Quotient*>(ptr); }
void e14_quotient_rule(void* ptr,uint64_t lo,uint64_t hi,const Term* terms,size_t n) {
  auto& q=*static_cast<Quotient*>(ptr);
  Rule r; r.lead=Key(lo)|(Key(hi)<<64);
  for(size_t i=0;i<n;i++) r.tail.emplace_back(key(terms[i]),residue(terms[i].coefficient,q.p));
  q.rules.push_back(std::move(r));
}
void e14_quotient_normal(void* ptr,const Term* input,size_t n) {
  auto& q=*static_cast<Quotient*>(ptr); q.normal(unpack(input,n,q.p));
}
void e14_quotient_mul(void* ptr,const Term* a,size_t na,const Term* b,size_t nb) {
  auto& q=*static_cast<Quotient*>(ptr);
  Poly out;
  for(size_t i=0;i<na;i++) for(size_t j=0;j<nb;j++) {
    const Key m=key(a[i])+key(b[j]);
    const int64_t c=(out[m]+a[i].coefficient*b[j].coefficient)%q.p;
    if(c) out[m]=c; else out.erase(m);
  }
  q.normal(std::move(out));
}
size_t e14_quotient_output_size(void* ptr) { return static_cast<Quotient*>(ptr)->output.size(); }
const Term* e14_quotient_output(void* ptr) { return static_cast<Quotient*>(ptr)->output.data(); }
void* e14_rank_new(int64_t p) { return new Rank(p); }
void e14_rank_delete(void* ptr) { delete static_cast<Rank*>(ptr); }
int e14_rank_insert(void* ptr,const Term* input,size_t n,Term* pivot) {
  auto& rank=*static_cast<Rank*>(ptr);
  Poly value=unpack(input,n,rank.p);
  while(!value.empty()) {
    auto current=std::min_element(value.begin(),value.end(),
      [](const auto& a,const auto& b){return a.first<b.first;});
    const Key m=current->first;
    const int64_t c=current->second;
    auto row=rank.rows.find(m);
    if(row==rank.rows.end()) {
      const int64_t inv=inverse(c,rank.p);
      std::vector<std::pair<Key,int64_t>> result;
      result.reserve(value.size());
      for(const auto& item:value) result.emplace_back(item.first,item.second*inv%rank.p);
      rank.rows.emplace(m,std::move(result));
      *pivot=term(m,1); return 1;
    }
    for(const auto& item:row->second) {
      auto found=value.find(item.first);
      const int64_t old=found==value.end()?0:found->second;
      const int64_t next=residue(old-c*item.second,rank.p);
      if(next) value[item.first]=next; else if(old) value.erase(item.first);
    }
  }
  return 0;
}
size_t e14_rank_size(void* ptr) { return static_cast<Rank*>(ptr)->rows.size(); }
void* e14_coordinates_new(int64_t p) { return new CoordinateEchelon(p); }
void e14_coordinates_delete(void* ptr) { delete static_cast<CoordinateEchelon*>(ptr); }
size_t e14_coordinates_size(void* ptr) { return static_cast<CoordinateEchelon*>(ptr)->rows.size(); }
int e14_coordinates_insert(void* ptr,const Term* input,size_t n,const Term* coords,size_t nc,Term* pivot) {
  auto& echelon=*static_cast<CoordinateEchelon*>(ptr);
  Poly value=unpack(input,n,echelon.p);
  Coordinates image;
  for(size_t i=0;i<nc;i++) {
    const int64_t c=residue(image[coords[i].lo]+coords[i].coefficient,echelon.p);
    if(c) image[coords[i].lo]=c; else image.erase(coords[i].lo);
  }
  while(!value.empty()) {
    auto current=std::min_element(value.begin(),value.end(),
      [](const auto& a,const auto& b){return a.first<b.first;});
    const Key m=current->first;
    const int64_t c=current->second;
    auto row=echelon.rows.find(m);
    if(row==echelon.rows.end()) {
      const int64_t inv=inverse(c,echelon.p);
      CoordinateRow result;
      for(const auto& item:value) result.polynomial.emplace_back(item.first,item.second*inv%echelon.p);
      for(const auto& item:image) result.image.emplace_back(item.first,item.second*inv%echelon.p);
      echelon.rows.emplace(m,std::move(result));
      *pivot=term(m,1); return 1;
    }
    subtract(value,row->second.polynomial,c,echelon.p);
    subtract(image,row->second.image,c,echelon.p);
  }
  echelon.save(image);
  return image.empty()?0:-1;
}
int e14_coordinates_reduce(void* ptr,const Term* input,size_t n) {
  auto& echelon=*static_cast<CoordinateEchelon*>(ptr);
  Poly value=unpack(input,n,echelon.p);
  Coordinates image;
  while(!value.empty()) {
    auto current=std::min_element(value.begin(),value.end(),
      [](const auto& a,const auto& b){return a.first<b.first;});
    const Key m=current->first;
    const int64_t c=current->second;
    auto row=echelon.rows.find(m);
    if(row==echelon.rows.end()) return -1;
    subtract(value,row->second.polynomial,c,echelon.p);
    subtract(image,row->second.image,-c,echelon.p);
  }
  echelon.save(image); return 0;
}
size_t e14_coordinates_output_size(void* ptr) { return static_cast<CoordinateEchelon*>(ptr)->output.size(); }
const Term* e14_coordinates_output(void* ptr) { return static_cast<CoordinateEchelon*>(ptr)->output.data(); }
}
