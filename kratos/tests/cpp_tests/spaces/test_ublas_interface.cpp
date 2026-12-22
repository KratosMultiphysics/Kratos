//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <string>

#if defined(_MSC_VER)
// Capture the STL configuration before including any uBLAS headers.
namespace {
constexpr int original_iterator_debug_level = _ITERATOR_DEBUG_LEVEL;
}
#endif

// Project includes
#include "includes/ublas_complex_interface.h"

// Keep <span> after uBLAS to exercise the MSVC include-order regression.
#if defined(_MSC_VER) && _MSVC_LANG >= 202002L
#include <span>
#endif

#include "testing/testing.h"

namespace Kratos::Testing {

#if defined(_MSC_VER)
KRATOS_TEST_CASE_IN_SUITE(UblasInterfacePreservesIteratorDebugLevel, KratosCoreFastSuite)
{
    KRATOS_EXPECT_EQ(_ITERATOR_DEBUG_LEVEL, original_iterator_debug_level);
}
#endif

} // namespace Kratos::Testing