#ifndef ERF_RRTMGP_AMREX_ARRAY_H
#define ERF_RRTMGP_AMREX_ARRAY_H

/**
 * Minimal AMReX-native multi-dimensional arrays for the AMReX port of the RRTMGP
 * kernels. This header deliberately does not include Kokkos: everything ported to
 * AMReX is written against these types only, so the port can later be built
 * without Kokkos at all.
 *
 * Indexing is row-major (the last index is fastest), which is the Kokkos
 * LayoutRight that ERF uses for every RRTMGP view.
 */

#include <AMReX_Arena.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>

#include <array>
#include <type_traits>

namespace rrtmgp::amrex_port {

/**
 * Non-owning view of N-dimensional contiguous row-major data. It is cheap to copy,
 * so device lambdas capture it by value, the way Kokkos lambdas capture views.
 */
template <typename T, int N>
struct Array
{
    using value_type           = T;
    using non_const_value_type = std::remove_const_t<T>;
    static constexpr int rank = N;

    T*                 p = nullptr;
    std::array<int, N> n {};

    Array () = default;

    template <typename... Ints, std::enable_if_t<sizeof...(Ints) == N, int> = 0>
    Array (T* a_p, Ints... a_n) noexcept : p(a_p), n{static_cast<int>(a_n)...} {}

    /** A writable array is also a read-only one */
    template <typename U, std::enable_if_t<std::is_same_v<T, U const> && !std::is_same_v<T, U>, int> = 0>
    Array (Array<U, N> const& a) noexcept : p(a.p), n(a.n) {}

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int extent (int d) const noexcept { return n[d]; }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T* data () const noexcept { return p; }

    /** The number of entries */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    long size () const noexcept
    {
        long s = 1;
        for (int d = 0; d < N; ++d) { s *= n[d]; }
        return s;
    }

    template <typename... Ints, std::enable_if_t<sizeof...(Ints) == N, int> = 0>
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T& operator() (Ints... idx) const noexcept
    {
        const int i[N] = {static_cast<int>(idx)...};
        long off = i[0];
        for (int d = 1; d < N; ++d) { off = off * n[d] + i[d]; }
        return p[off];
    }
};

namespace detail {
inline amrex::Arena*&
scratch_arena_ptr () noexcept
{
    static amrex::Arena* arena = nullptr;
    return arena;
}
} // namespace detail

/**
 * Use arena for the scratch arrays, or The_Async_Arena when it is null. On CPU,
 * The_Async_Arena is malloc and free, which return large blocks to the operating
 * system, so every call would fault its scratch memory in again; the AMReX backend
 * therefore gives a caching arena here on CPU.
 */
inline void
set_scratch_arena (amrex::Arena* arena) noexcept
{
    detail::scratch_arena_ptr() = arena;
}

/** The arena of the scratch arrays */
inline amrex::Arena*
scratch_arena () noexcept
{
    amrex::Arena* arena = detail::scratch_arena_ptr();
    return (arena != nullptr) ? arena : amrex::The_Async_Arena();
}

/**
 * Owning scratch array from scratch_arena(), which plays the role of RRTMGP's
 * MemPoolSingleton. On GPU the memory is released in stream order, so it is safe
 * to let it go out of scope while kernels that use it are still queued.
 */
template <typename T, int N>
class ScratchArray
{
public:
    template <typename... Ints, std::enable_if_t<sizeof...(Ints) == N, int> = 0>
    explicit ScratchArray (Ints... a_n)
    {
        long size = 1;
        for (int e : {static_cast<int>(a_n)...}) { size *= e; }
        T* p = static_cast<T*>(scratch_arena()->alloc(sizeof(T) * size));
        m_arr = Array<T, N>(p, a_n...);
    }

    ~ScratchArray () { scratch_arena()->free(m_arr.p); }

    ScratchArray (const ScratchArray&) = delete;
    ScratchArray& operator= (const ScratchArray&) = delete;
    ScratchArray (ScratchArray&&) = delete;
    ScratchArray& operator= (ScratchArray&&) = delete;

    [[nodiscard]] const Array<T, N>& array () const noexcept { return m_arr; }

private:
    Array<T, N> m_arr;
};

/**
 * Replacements for RRTMGP's FLATTEN_MD_KERNEL2/3/4 with LayoutRight: one flat
 * ParallelFor whose index is unflattened with the last index fastest, exactly as
 * conv::unflatten_idx_right does, so the two versions touch memory in the same
 * order.
 */
template <typename F>
void
flat_for (int n1, int n2, F&& f)
{
    amrex::ParallelFor(n1 * n2, [=] AMREX_GPU_DEVICE (int idx) noexcept
    {
        const int i1 = idx / n2;
        const int i2 = idx % n2;
        f(i1, i2);
    });
}

template <typename F>
void
flat_for (int n1, int n2, int n3, F&& f)
{
    amrex::ParallelFor(n1 * n2 * n3, [=] AMREX_GPU_DEVICE (int idx) noexcept
    {
        const int i1 =  idx / (n3 * n2);
        const int i2 = (idx / n3) % n2;
        const int i3 =  idx % n3;
        f(i1, i2, i3);
    });
}

template <typename F>
void
flat_for (int n1, int n2, int n3, int n4, F&& f)
{
    amrex::ParallelFor(n1 * n2 * n3 * n4, [=] AMREX_GPU_DEVICE (int idx) noexcept
    {
        const int i1 =  idx / (n4 * n3 * n2);
        const int i2 = (idx / (n4 * n3)) % n2;
        const int i3 = (idx / n4) % n3;
        const int i4 =  idx % n4;
        f(i1, i2, i3, i4);
    });
}

} // namespace rrtmgp::amrex_port
#endif
