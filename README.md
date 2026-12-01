# BiPo212 Agent Benchmark v2.0

作者：杨开为（Yang Kaiwei）。基于探测器中 BiPo212 衰变物理过程构建的科研 Agent 评测任务。
数据为合成数据，含 20 万观测窗口；考察数据筛选、形状学习、事件配对及参数重建。

## 内容

- `tasks/physical-sciences/physics/bipo212-reconstruction/`：题面、容器配置、参考解、独立评分器、生成工具和本轮验证证据。
- `VERSION`：发布版本 2.0.0；task.toml 的 schema_version 保留原格式版本。
- `SHA256SUMS.json`：发行文件校验清单。

## 本轮参考结果

本地 Python 3.13 运行：20 万窗口，耗时 12310.6 秒（约 3 小时 25 分钟）。
348 个候选中 345 个真实配对，327 个重建合格；效率 96.10%，纯度 99.14%，重建合格率 94.78%，reward=1。
本轮尚未进行干净 Docker 环境的端到端复跑。旧版本模型成绩未作为 v2.0 成绩收录。

## 安装与验证

在任务目录执行：

```sh
python -m pip install -r environment/requirements.txt
python -I -B authoring/tools/check_package.py
python -I -B solution/solve.py environment/data output/reference/candidates.csv
python -I -B tests/test_outputs.py --data-dir environment/data --truth-dir tests --candidates output/reference/candidates.csv --log-dir output/reference/grade
```

check_package.py 会校验数据和文件哈希，并使用当前真值重新评分附带参考候选。
容器运行入口见任务 README.md、task.toml、solution/solve.sh 和 tests/test.sh。

## 上传文件

GitHub 仓库使用 `BiPo212-v2.0-source.zip` 内的源码文件；完整数据附件为 `BiPo212-v2.0-data.zip`，放在同一版本 Release 的附件中。
下载数据附件后，在仓库根目录解压，保留 tasks/ 目录结构，即可恢复完整任务。
`BiPo212-v2.0-full.zip` 是包含代码和数据的完整离线包，也可作为 Release 附件。

## 版本说明

v2.0 沿用 v1.5 数据、求解算法与评分阈值，更新参考验证证据并加入实际重评分检查。
任务作者联系方式仍为 example.invalid 占位，上传前可在 task.toml 和任务 README 中替换。
许可证尚未指定。
