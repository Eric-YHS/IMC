// minimal wrapper test
#define _CRT_SECURE_NO_WARNINGS
#define QEM_V320_ENTRYPOINT qem_v391_baseline_main
#include "qem_v391.cpp"
#undef QEM_V320_ENTRYPOINT
int main(){qem_v391_baseline_main();return 0;}
