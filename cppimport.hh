#if !defined(_SIMPLE_VECTOR_)

#if defined(_WITH_CLANGPP_)
#if defined(IA32)
void* operator new(unsigned long size);
void* operator new[](unsigned long size);
void* operator new(unsigned long size, void* ptr) noexcept;
void* operator new[](unsigned long size, void* ptr) noexcept;
#else
void* operator new(size_t size);
void* operator new[](size_t size);
void* operator new(size_t size, void* ptr) noexcept;
void* operator new[](size_t size, void* ptr) noexcept;
#endif
#elif defined(_WITH_GPP_)
#if defined(IA32)
inline void* operator new(long unsigned int, void* __p) noexcept { return __p; }
inline void* operator new[](long unsigned int, void* __p) noexcept { return __p; }
#else
inline void* operator new(size_t, void* __p) noexcept { return __p; }
inline void* operator new[](size_t, void* __p) noexcept { return __p; }
#endif
#else
// XXX: including new or not causes prediction behaviour large change.
//      don't know why.
#include <new>
#endif

template <typename T> T&& move(T& x) { return static_cast<T&&>(x); }

#if defined(_OPENMP)
extern vector<size_t> base;
extern vector<size_t> last;
extern vector<size_t> lastptr;
extern vector<vector<size_t> > alloc;
extern vector<vector<bool> >  in_use;
extern vector<omp_lock_t> alloc_lock;
#else
extern size_t base;
extern size_t last;
extern size_t lastptr;
extern size_t sam_upper;
extern size_t *v_alloc;
extern int *in_use;
#endif

template <typename T> class SimpleAllocator {
public:
  typedef T* pointer;
  typedef const T* const_pointer;
  typedef T value_type;
  size_t vmlieonn() {
    return 1024 * 1024 * 1024;
  }
   SimpleAllocator() { }
  template <typename U>  SimpleAllocator(const SimpleAllocator<U>&) { }
   ~SimpleAllocator() { }
   T* allocate(size_t n) {
    n *= sizeof(T);
    n  = (n + _SIMPLEALLOC_ - 1) / _SIMPLEALLOC_ * _SIMPLEALLOC_;
#if defined(_OPENMP)
    const int tid(omp_get_thread_num());
    omp_set_lock(&alloc_lock[tid]);
    if(alloc[tid].size() <= lastptr[tid]) {
      alloc[tid].resize(alloc[tid].size() * 2, 0);
      in_use[tid].resize(in_use[tid].size() * 2, false);
    }
    alloc[tid][lastptr[tid]] = n;
    in_use[tid][lastptr[tid] ++] = true;
    last[tid] += n;
    assert(last[tid] - base[tid] <
      (tid ? vmlieonn() / omp_get_max_threads() / 2 : vmlieonn() / 2) );
    T* res(reinterpret_cast<T*>(last[tid] - n));
    omp_unset_lock(&alloc_lock[tid]);
    return res;
#else
    if(M_ALLOC <= lastptr) { puts("pool full.\n"); for(;;) ; }
    v_alloc[lastptr] = n;
    in_use[lastptr ++] = 1;
    last += n;
    if(! (last < sam_upper)) { puts("memory full.\n"); for(;;) ;}
    return reinterpret_cast<T*>(last - n);
#endif
  }
   void deallocate(T* p, size_t n) {
    size_t pp(reinterpret_cast<size_t>(p));
#if defined(_OPENMP)
    int tid(0);
    for( ; tid < omp_get_max_threads(); tid ++)
      if(base[tid] <= pp && pp <= last[tid]) break;
    omp_set_lock(&alloc_lock[tid]);
    size_t work(last[tid]);
    bool   flag(false);
    int    i;
    for(i = lastptr[tid] - 1; 0 <= i; i --) {
      if((work -= alloc[tid][i]) == pp) break;
      flag = flag || in_use[tid][i];
    }
    in_use[tid][i] = false;
    assert(0 <= i && pp == work);
    if(! flag) {
      for(-- i; 0 < i; i --) {
        if(in_use[tid][i]) break; work -= alloc[tid][i]; }
      last[tid]    = work;
      lastptr[tid] = i + 1;
    }
    omp_unset_lock(&alloc_lock[tid]);
#else
    size_t work(last);
    bool   flag(false);
    int    i;
    for(i = lastptr - 1; 0 <= i; i --) {
      if((work -= v_alloc[i]) == pp) break;
      flag = flag || in_use[i];
    }
    if(work != pp) { puts("free bug\n"); for(;;) ; }
    in_use[i] ^= in_use[i];
    if(! flag) {
      for(-- i; 0 < i; i --) { if(in_use[i]) break; work -= v_alloc[i]; }
      last = work;
      lastptr = i + 1;
    }
#endif
  }
  T* address(T& x) const { return reinterpret_cast<T*>(&x); }
  T* address(const T& x) const { return reinterpret_cast<T*>(&x); }
  T* allocate(size_t n, const void*) { return allocate(n); }
  size_t max_size() const { return vmlieonn() / sizeof(T); }
  template <typename U, class ... _Args>  void construct(U* p, _Args&& ... __args) {
    ::new ((void*)p) U(static_cast<_Args&&>(__args)...);
  }
  void destroy(T* p) { p->~T(); }
  bool operator == (const SimpleAllocator<T>& x) { return true; }
  bool operator != (const SimpleAllocator<T>& x) { return false; }
};

template <typename T, class _Allocator = SimpleAllocator<T> > class vector {
private:
  void initmem() { sz ^= sz; sz_alloc ^= sz_alloc; entity = reinterpret_cast<T*>(size_t(0)); }
public:
  vector<T, _Allocator>() { initmem(); }
  vector<T, _Allocator>(const int s) { initmem(); resize(s); }
  vector<T, _Allocator>(const vector<T, _Allocator>& x) { initmem(); *this = x; }
  vector<T, _Allocator>(vector<T, _Allocator>&& x) { initmem(); *this = x; }
  ~vector<T, _Allocator>() { for(int i = 0; i < sz_alloc; i ++) entity[i].~T(); if(sz_alloc || reinterpret_cast<size_t>(entity) ) alloc.deallocate(entity, sz_alloc); initmem(); }
  void reserve(const size_t& nsz) {
    if(nsz < sz) return;
    if(! entity || sz_alloc != nsz) {
      T* nentity(alloc.allocate(nsz));
      for(int i = 0; i < nsz; i ++) ::new ((void*)(&nentity[i])) T();
      if(entity) {
        // XXX: entity << base.
        for(int i = 0; i < sz; i ++) nentity[i] = move(entity[i]);
        for(int i = 0; i < sz_alloc; i ++) entity[i].~T();
        alloc.deallocate(entity, sz_alloc);
      }
      entity = nentity;
    }
    sz_alloc = nsz;
  }
  void resize(const size_t& nsz, const T& obj = T()) { 
    if(sz_alloc < nsz) reserve(nsz);
    if(sz < nsz) for(int i = sz; i < nsz; i ++) entity[i] = obj;
    else for(int i = nsz; i < sz; i ++) entity[i] = obj;
    sz = nsz;
  }
  void emplace_back(const T& obj) { T nobj(obj); emplace_back(move(nobj)); }
  void emplace_back(T&& obj) {
    if(! sz_alloc) reserve(20);
    if(sz_alloc <= sz + 1) reserve(sz_alloc * 2);
    entity[sz ++] = obj;
  }
  vector<T, _Allocator>& operator = (const vector<T, _Allocator>& x) {
    if(! size() && ! x.size()) return *this;
    if(size() != x.size()) resize(x.size());
    for(int i = 0; i < x.size(); i ++) entity[i] = x.entity[i];
    return *this;
  }
  vector<T, _Allocator>& operator = (vector<T, _Allocator>&& x) {
    if(! size() && ! x.size()) return *this;
    if(sz_alloc && reinterpret_cast<size_t>(entity)) {
      for(int i = 0; i < sz_alloc; i ++) entity[i].~T();
      alloc.deallocate(entity, sz_alloc);
    }
    sz       = x.sz;
    sz_alloc = x.sz_alloc;
    entity   = x.entity;
    alloc    = x.alloc;
    x.initmem();
    return *this;
  }
  const T& operator [] (const size_t& idx) const { if(! (0 <= idx && idx < sz) ) { puts("ptr bug.\n"); for(;;) ; } return entity[idx]; }
  T& operator [] (const size_t& idx) { if(! (0 <= idx && idx < sz) ) { puts("ptr bug.\n"); for(;;) ; } return entity[idx]; }
  size_t size() const { return sz; }
  size_t sz;
  size_t sz_alloc;
  T*  entity;
  _Allocator alloc;
};

template <typename T, typename U> class pair {
public:
  T first;
  U second;
};

template <typename T, typename U> pair<T, U> make_pair(const T& f, const U& s) {
  pair<T, U> res;
  res.first = f;
  res.second = s;
  return res;
}

template <typename T> T abs(const T& x) { return x < T(int(0)) ? - x : x; }
int abs(const int& x) { return x < 0 ? - x : x; }

template <typename T> void swap(T& x, T& y) {
  const T xx(x);
  x = y; y = xx;
  return;
}

class string {
public:
  string() { buf.reserve(_FLOAT_BITS_ * 2 + 4); }
  string(const char* x) { *this = x; }
  string(const string& x) { *this = x; }
  string(string&& x) { *this = x; }
  string  operator + (const string& x) { string res(*this); return res += x; }
  string& operator += (const string& x) {
    buf.reserve(buf.size() + x.buf.size());
    for(int i = 0; i < x.buf.size(); i ++) buf.emplace_back(x.buf[i]);
    return *this;
  }
  string  operator + (const char& x) { string res(*this); return res += x; }
  string& operator += (const char& x) { buf.emplace_back(x); return *this; }
  string& operator = (const string& x) { buf = x.buf; return *this; }
  string& operator = (string&& x) { buf = move(x.buf); return *this; }
  string& operator = (const char* x) {
    int sz(0);
    for( ; x[sz]; sz ++) ;
    buf.reserve(sz);
    for(int i = 0; i < sz; i ++) buf.emplace_back(x[i]);
    return *this;
  }
  const char& operator [] (const int& idx) const { return buf[idx]; }
  int size() const { return buf.size(); }
  vector<char, SimpleAllocator<char> > buf;
};

// stub:
static string to_string(const int& x) { return string(); }
static string to_string(const size_t& x) { return string(); }

#if defined(max)
#undef max
#endif
#if defined(min)
#undef min
#endif
#define max(x,y) ((x)<(y)?(y):(x))
#define min(x,y) ((x)<(y)?(x):(y))

#define _SIMPLE_VECTOR_
#endif

