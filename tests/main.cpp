#include <cstring>
#include "test.h"

std::vector<TestCase>& registry() { static std::vector<TestCase> r; return r; }
int gFailures = 0;

int main(int argc, char** argv) {
    int ran = 0;
    for (auto& t : registry()) {
        if (argc > 1 && std::strcmp(argv[1], t.suite)) continue;
        int before = gFailures;
        t.fn();
        std::printf("%s %s: %s\n", gFailures == before ? "ok  " : "FAIL", t.suite, t.name);
        ++ran;
    }
    std::printf("%d tests, %d failed checks\n", ran, gFailures);
    return gFailures || !ran;
}
