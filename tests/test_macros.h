#pragma once
#ifndef MTM_TEST_MACROS_H
#define MTM_TEST_MACROS_H

#include <cmath>
#include <cstdlib>
#include <iostream>

#define MTM_CHECK(cond)                                                     \
    do {                                                                    \
        if (!(cond)) {                                                      \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__           \
                      << " assertion failed: " << #cond << std::endl;       \
            std::abort();                                                   \
        }                                                                   \
    } while (false)

#define MTM_CHECK_NEAR(a, b, tol)                                           \
    do {                                                                    \
        const double _mtm_a = static_cast<double>(a);                       \
        const double _mtm_b = static_cast<double>(b);                       \
        const double _mtm_t = static_cast<double>(tol);                     \
        const double _mtm_diff = std::abs(_mtm_a - _mtm_b);                 \
        if (!std::isfinite(_mtm_diff) || _mtm_diff > _mtm_t) {              \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__           \
                      << " expected |" << #a << " - " << #b << "| <= "      \
                      << _mtm_t << ", got " << _mtm_a << " vs " << _mtm_b   \
                      << " (diff=" << _mtm_diff << ")" << std::endl;        \
            std::abort();                                                   \
        }                                                                   \
    } while (false)

#endif // MTM_TEST_MACROS_H
