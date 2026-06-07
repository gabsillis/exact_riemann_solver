
# === Library for inviscid euler equations Riemann solver in 1D ===
add_library(riemann.euler_1d)
add_library(riemann::euler_1d ALIAS riemann.euler_1d)

target_sources(riemann.euler_1d
    PRIVATE riemann_euler_1d.cpp
    PUBLIC
    FILE_SET HEADERS
    BASE_DIRS include
    riemann_euler_1d.hpp
)

# === Application for evaluating the riemann problems ===
add_executable(riemann_app riemann_app.cpp)
target_link_libraries(riemann_app riemann.euler_1d)
target_compile_features(riemann_app PUBLIC cxx_std_20)
