# The historical checkout hard-codes -ffast-math on its BESLE target.
# Change only that target's arithmetic options after it has been declared.
function(match_reference_math)
    get_target_property(flags BESLE COMPILE_OPTIONS)
    if(NOT "-ffast-math" IN_LIST flags)
        message(FATAL_ERROR "Unexpected arithmetic flags on the phase 2 reference")
    endif()
    list(REMOVE_ITEM flags -ffast-math)
    set_property(TARGET BESLE PROPERTY COMPILE_OPTIONS ${flags} -fno-fast-math -ffp-contract=off)
endfunction()
cmake_language(DEFER CALL match_reference_math)
