#include "harness.H"
#include <cstring>

int main (int argc, char** argv)
{
    const MYNNConstants c{};
    const int nper = 20;
    const auto cases = make_cases(nper, c);
    int nfail = 0;
    for (const auto& t : test_registry()) {
        if (argc > 1 && std::strstr(t.name, argv[1]) == nullptr) { continue; }
        std::printf("%s\n", t.name);
        if (!t.fn(cases, c)) { ++nfail; }
    }
    std::printf("%s (%d failing)\n", nfail ? "FAILED" : "ALL PASSED", nfail);
    return nfail ? 1 : 0;
}
