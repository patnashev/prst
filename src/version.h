#pragma once

//#define BOINC
//#define NETPRST

#define PRST_VERSION "15.0"
#define VERSION_BUILD "2008"

inline void print_banner(const std::string& arithmetic_name)
{
    printf("PRST version " PRST_VERSION "." VERSION_BUILD);
    arithmetic::Arithmetic* arithmetic = arithmetic::Arithmetic::get(arithmetic_name);
    if (arithmetic != nullptr)
        printf(", %s", arithmetic->version().data());
#ifdef GMP
    arithmetic::GMPArithmetic* gmp = dynamic_cast<arithmetic::GMPArithmetic*>(&arithmetic::GiantsArithmetic::default_arithmetic());
    if (gmp != nullptr)
        printf(", GMP library version %s", gmp->version().data());
#endif
    printf("\n");
}
