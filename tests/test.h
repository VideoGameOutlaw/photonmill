#pragma once
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

struct TestCase { const char* suite; const char* name; std::function<void()> fn; };
std::vector<TestCase>& registry();
extern int gFailures;
struct Register { Register(const char* s, const char* n, std::function<void()> f) { registry().push_back({s, n, f}); } };

#define PM_CAT2(a, b) a##b
#define PM_CAT(a, b) PM_CAT2(a, b)
#define TEST(suite, name)                                       \
    static void PM_CAT(test_, __LINE__)();                      \
    static Register PM_CAT(reg_, __LINE__)(#suite, name, PM_CAT(test_, __LINE__)); \
    static void PM_CAT(test_, __LINE__)()
#define CHECK(c) do { if (!(c)) { ++gFailures; std::printf("    FAILED %s:%d: %s\n", __FILE__, __LINE__, #c); } } while (0)
#define CHECK_NEAR(a, b, tol) do { double va = (a), vb = (b); if (!(std::fabs(va - vb) <= (tol))) { ++gFailures; \
    std::printf("    FAILED %s:%d: %s = %.7g, expected %.7g +- %.2g\n", __FILE__, __LINE__, #a, va, vb, double(tol)); } } while (0)
