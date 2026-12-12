// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#pragma once

#include <array>
#include <initializer_list>
#include <type_traits>

namespace Kratos::Geo
{

template <typename TLookup>
auto find_umat_function(const TLookup& rLookup, bool PreferUnderscore)
    -> std::invoke_result_t<TLookup, const char*>
{
    // Keep the original lowercase entry point first when a library exports multiple names.
    constexpr std::array names{"umat", "Umat", "UMAT"};
    constexpr std::array names_with_underscore{"umat_", "Umat_", "UMAT_"};

    for (const bool use_underscore : {PreferUnderscore, !PreferUnderscore}) {
        for (const auto* name : use_underscore ? names_with_underscore : names) {
            if (auto p_function = rLookup(name)) return p_function;
        }
    }
    return nullptr;
}

} // namespace Kratos::Geo
