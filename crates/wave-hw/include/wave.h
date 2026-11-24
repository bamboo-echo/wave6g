#ifndef WAVE6G_H
#define WAVE6G_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 版本 3：批句柄按运行时能力选标量/AVX2。 */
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

#ifdef __cplusplus
}
#endif

#endif /* WAVE6G_H */
