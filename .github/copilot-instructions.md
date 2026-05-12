# Overkit Copilot 指令

## 项目结构
- Overkit 是一个面向结构化、节点中心网格的 C++11/C99 overset-mesh 库。
- 对外的总入口头文件是 src/overkit.hpp；客户端代码应包含 <overkit.hpp>。
- 主实现分布在 src/core/、src/core-c/、src/extras/ 和 src/extras-c/。
- 支持示例和测试的辅助代码位于 support/；可执行示例位于 examples/；基于 GoogleTest 的单元测试位于 tests/。

## 构建与依赖模型
- 仅使用源外 CMake 构建；顶层 CMakeLists.txt 会拒绝源内构建。
- 常用选项包括 BUILD_SHARED_LIBS、EXAMPLES、TESTS、COVERAGE、PROFILE、HDF5、CGNS、XPACC。
- MPI 为必需依赖。CMake 会自动检测 MPI 包装器或查找外部 MPI 安装。
- 在 Windows/MinGW 上，经过验证的配置使用 MS-MPI；示例程序在最终链接时可能需要显式链接 msmpi。
- HDF5 和 CGNS 为可选依赖。示例目标和 support 源文件会根据 HAVE_HDF5 / HAVE_CGNS 进行条件编译。

## 开发流程
- 构建示例时使用 -DEXAMPLES=ON；生成结果位于 <build>/examples/。
- 启用测试时使用 -DTESTS=ON；可通过 ctest 或 test-v 目标运行。
- 覆盖率使用 coverage 和 coverage-clean 自定义目标，且需要 GNU 编译器。
- 性能分析通过 -DPROFILE=ON 控制，并使用编译器对应的 -pg / -p 参数。

## 代码与 API 约定
- `ovk::range` 不能直接遍历；应使用 `Begin(dim)` / `End(dim)` 循环，或 `core::ForEach`。
- `CreateGrids`、`CreateGeometries` 和 `CreateStates` 等网格创建辅助函数需要数组式输入，不接受仅靠花括号的临时量。
- 连通性检查应使用 `connectivity_m::Extents()`、`Coords()`、`InterpCoefs()`、`Destinations()`、`DestinationRanks()`，以及 `connectivity_n::Points()`、`Sources()`、`SourceRanks()`。
- 示例代码通常通过 `Grid.LocalRange()` / `Grid.GlobalRange()` 获取范围，并基于这些范围构造几何和状态数据。

## CGNS 与示例集成
- CGNS 支持实现于 support/CGNS*.{cpp,h,hpp} 中，仅在 HAVE_CGNS 为真时编译。
- CGNS 示例，如 examples/BoxInBox_CGNS.cpp、examples/CGNSMinimal.cpp 和 examples/overkit_wing_body.cpp，会显式使用 `cg_open` / `cg_close` 并枚举 base 和 zone。
- 新增或修改 CGNS 示例时，应同步更新 examples/CMakeLists.txt，并保留 if(HAVE_CGNS) 守卫。
- support/ 同时包含示例和测试运行时辅助功能，例如命令行解析、调试辅助、XDMF I/O 和 CGNS I/O。

## 文件级约束
- 保持现有的基于 target 的 CMake 风格；新增库或可执行文件应沿用当前的 `target_*` 模式。
- 保持公共头文件与构建树中生成的头文件与 CMake 中现有的复制/安装命令一致。
- 优先采用最小化、局部化修改，并保持现有目录结构与命名风格一致。

## 智能体编写代码规范
- 先理解上下文，再修改代码；优先阅读相关文件、现有实现和构建配置。
- 默认只做最小必要改动，避免无关重构、无关格式化和大范围文件重排。
- 保持现有代码风格、命名习惯、缩进和 API 设计，不要随意改变公共接口。
- 如果修改影响构建、测试或示例，应同步检查对应的 CMake、测试或示例注册项。
- 涉及平台差异时，优先遵循现有的 Windows/MinGW、MPI、CGNS、HDF5 兼容方式。
- 新增功能时，优先复用已有工具函数、类型和目录分层，不重复造轮子。
- 修改后应验证结果；如可能，检查编译错误、相关测试或受影响文件的错误信息。
- 不要假设未确认的行为；遇到不确定点，应继续查找上下文或按最保守的方式实现。
- 不要使用命令行修改文件，应该直接编辑文件。