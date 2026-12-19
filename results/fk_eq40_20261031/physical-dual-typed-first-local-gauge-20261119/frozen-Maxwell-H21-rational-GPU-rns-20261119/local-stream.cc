#include <gmp.h>
#include <cstring>
#include <istream>
#include <ostream>
#include <string>
std::istream& operator>>(std::istream& f,mpz_ptr z){
    std::string s;
    if(f>>s)if(mpz_set_str(z,s.c_str(),10)!=0)f.setstate(std::ios::failbit);
    return f;
}
std::ostream& operator<<(std::ostream& f,mpz_srcptr z){
    char* s=mpz_get_str(nullptr,10,z);
    f<<s;
    void (*release)(void*,size_t)=nullptr;
    mp_get_memory_functions(nullptr,nullptr,&release);
    release(s,std::strlen(s)+1);
    return f;
}
