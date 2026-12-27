# 贡献流程

这个仓库的优先级是**可复算的证据**，不是提交数量。任何改变行为、读数或文档结论的
PR 都要带测试或 CSV；负结果也可以合并，但不能粉饰。

## 分支与提交

- `master` 受保护，不直接推送；从最新 `master` 开短分支。
- 分支命名：`feat/<topic>`、`fix/<topic>`、`docs/<topic>`、`test/<topic>`。
- 提交信息用前缀：`feat:`、`fix:`、`docs:`、`test:`、`refactor:`。
- 一个 PR 只做一件事；不要把无关的格式化、重构和功能混在一起。

## 本地检查

在仓库根目录：

```powershell
cargo test --workspace --locked
cargo build --workspace --release --locked
```

Windows 本机构建若遇到页面文件或链接器限制，按 `README.md` 的六条环境变量执行；
CI 在 `ubuntu-latest` 上跑同样的 `--locked` 命令。

## PR 要求

PR 模板里的证据栏必须填：

1. 测试命令与结果；
2. 如果是读数变更，附 `wave-bench` 命令、配置、种子、帧数和 CSV 路径；
3. 明确边界：没有做什么、已知失败模式、`0/N` 的统计上界；
4. 文档同步：`README.md`、对应 `docs/M1-*.md`、`docs/testing-matrix.md`、
   `docs/roadmap.md`（按需）。

CI 的两个必需检查是 `test` 和 `build-release`；两者都绿才能合并。合并使用
squash，合并后删除分支。

## 证据规则

- 测试数、吞吐、BER/BLER 必须是本轮实际跑出的；不复制旧读数冒充新结果。
- `0/200` 只表示未观测到，95% 上界约 1.5%；不要写成“零 BLER”。
- 性能读数写明机器、release/debug、迭代上限；跨机器不承诺。
- 不引入新的外部 Rust 依赖；不把三值逻辑塞进 GF(2) 主链路。
- 不提交 `.exe`、`.pdb`、`target/`、`.venv-ref/`、凭据或本地绝对路径。

## Issue

- Bug 用 `Bug report` 模板，必须带最小复现和配置。
- 新能力/实验用 `Feature / experiment request` 模板，先写判据再实现。
