## 变更

<!-- 一句话说明这个 PR 改变了什么，以及为什么。 -->

## 证据

- [ ] `cargo test --workspace --locked` 通过
- [ ] `cargo build --workspace --release --locked` 通过
- [ ] 行为/读数变更附复算命令与 CSV（写明配置、种子、帧数）
- [ ] 负结果保留原始数据，没有把 `0/N` 写成零 BLER
- [ ] 文档已同步：`README.md`、对应 `docs/M1-*.md`、`docs/testing-matrix.md`、
      `docs/roadmap.md`（按需）

## 边界

<!-- 明确没有做什么、已知失败模式、统计上界或未覆盖场景。 -->

## Checklist

- [ ] 没有引入新的外部 Rust 依赖
- [ ] 新增/修改测试能覆盖边界或反例
- [ ] 提交信息符合 `feat:` / `fix:` / `docs:` / `test:` / `refactor:`
- [ ] 不包含凭据、私钥、生成物或本地路径
