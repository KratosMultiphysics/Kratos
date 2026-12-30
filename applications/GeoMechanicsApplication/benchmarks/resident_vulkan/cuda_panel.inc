// The shared pivot shader uses one 16-thread block per panel. Limit shuffle
// participation to that half warp, also in double precision.
constexpr unsigned PanelMask = (1u << BLOCK) - 1u;

__device__ inline R subgroupMax(R x)
{
    for (int d = BLOCK / 2; d; d /= 2)
        x = max(x, __shfl_xor_sync(PanelMask, x, d, BLOCK));
    return x;
}

__device__ inline unsigned subgroupMin(unsigned x)
{
    for (int d = BLOCK / 2; d; d /= 2)
        x = min(x, __shfl_xor_sync(PanelMask, x, d, BLOCK));
    return x;
}

__device__ inline R subgroupShuffle(R x, unsigned lane)
{
    return __shfl_sync(PanelMask, x, lane, BLOCK);
}

__device__ inline R4 subgroupShuffle(R4 x, unsigned lane)
{
    return R4(subgroupShuffle(x.x, lane), subgroupShuffle(x.y, lane),
              subgroupShuffle(x.z, lane), subgroupShuffle(x.w, lane));
}
