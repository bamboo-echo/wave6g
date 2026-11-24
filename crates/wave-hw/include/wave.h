#ifndef WAVE6G_H
#define WAVE6G_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 版本 4：新增 38.212 NR 8 路 AVX2 批解码句柄。 */
uint32_t wave_version(void);

/* 本进程可用后端：0 = 标量，1 = AVX2 可用（仅 16 路批句柄）。单路始终标量。 */
uint32_t wave_backend(void);

size_t wave_ldpc_k(void);
size_t wave_ldpc_n(void);

/* 单路编码 / 解码。返回 0 成功（解码返回 1 收敛、0 未收敛），负数为错误。 */
int32_t wave_ldpc_encode(const uint8_t *input, uint8_t *out);
int32_t wave_ldpc_decode_f32(const float *llr, uint8_t *out, uint32_t iters);
int32_t wave_ldpc_decode_i8(const int8_t *llr, uint8_t *out, uint32_t iters);

/* 批量解码句柄。 */
typedef struct WaveBatch WaveBatch;

WaveBatch *wave_batch_new(uint32_t batch);
void wave_batch_free(WaveBatch *handle);
uint32_t wave_batch_size(const WaveBatch *handle);

/* 句柄实际后端：0 = 标量，1 = AVX2；空指针返回 0。 */
uint32_t wave_batch_backend(const WaveBatch *handle);

/*
 * llr 长度 batch * N，按 b * N + v 排；
 * out 长度 batch * N；
 * converged 可为 NULL，否则长度 batch，写入 0/1。
 *
 * 返回 0 成功；-1 panic；-2 空指针。
 * 句柄创建后，本调用热路径不再分配内存。
 */
int32_t wave_batch_decode_i8(WaveBatch *handle,
                             const int8_t *llr,
                             uint8_t *out,
                             uint32_t iters,
                             uint8_t *converged);

/*
 * 38.212 NR LDPC 批解码句柄（固定 8 路、AVX2、f32 LLR）。
 *
 * bg：1 = BG1，2 = BG2；z 必须是 38.212 表 5.3.2-1 的 lifting。
 * 失败返回 NULL。N/K 由句柄查询。
 */
typedef struct WaveNrBatch WaveNrBatch;

WaveNrBatch *wave_nr_batch_new(uint32_t bg, uint32_t z);
void wave_nr_batch_free(WaveNrBatch *handle);
size_t wave_nr_batch_n(const WaveNrBatch *handle);
size_t wave_nr_batch_k(const WaveNrBatch *handle);

/*
 * llr 长度 8 * N，按 b * N + v 排；out 长度 8 * N；
 * converged 可为 NULL，否则长度 8。
 *
 * 返回 1 整批收敛、0 有码字未收敛、-1 panic、-2 空指针。
 */
int32_t wave_nr_batch_decode_f32(WaveNrBatch *handle,
                                 const float *llr,
                                 uint8_t *out,
                                 uint32_t iters,
                                 uint8_t *converged);

/*
 * 同句柄的 16 路 i8 解码。llr/out 长度 16 * N，按 b * N + v 排；
 * converged 长度 16，可为 NULL。
 *
 * 注意：i8 输入必须按信道信噪比缩放（本仓仿真实测 8 倍）；直接把原始
 * f32 LLR 四舍五入成 i8（幅度约 ±2）会因量化过粗而完全译不出来。
 */
int32_t wave_nr_batch_decode_i8(WaveNrBatch *handle,
                                const int8_t *llr,
                                uint8_t *out,
                                uint32_t iters,
                                uint8_t *converged);

#ifdef __cplusplus
}
#endif

#endif /* WAVE6G_H */
