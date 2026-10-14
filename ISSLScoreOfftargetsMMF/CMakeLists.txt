# Boost
find_package(Boost REQUIRED COMPONENTS regex iostreams)

# OpenMP
find_package(OpenMP REQUIRED)

# # Add ExtractOfftarget executable
# add_executable (ISSLScoreOfftargetsMMF ISSLScoreOfftargetsMMF.cpp ISSLScoreOfftargetsMMF.hpp)
# target_link_libraries(ISSLScoreOfftargetsMMF PRIVATE Boost::boost Boost::dynamic_linking Boost::regex Boost::iostreams OpenMP::OpenMP_CXX utils otScorePenalties)

# target_compile_options(ISSLScoreOfftargetsMMF PRIVATE
#     -O3
#     -march=native
# )

# Add ExtractOfftarget executable
add_executable (ISSLScoreOfftargetsMMF_AVX2 ISSLScoreOfftargetsMMF_AVX2.cpp ISSLScoreOfftargetsMMF.hpp)
target_link_libraries(ISSLScoreOfftargetsMMF_AVX2 PRIVATE Boost::boost Boost::dynamic_linking Boost::regex Boost::iostreams OpenMP::OpenMP_CXX utils otScorePenalties)

target_compile_options(ISSLScoreOfftargetsMMF_AVX2 PRIVATE
    -O3
    -mavx2
    -mpopcnt
)