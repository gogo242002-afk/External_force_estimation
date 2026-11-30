# 动量观测器与阻抗反馈的最小实现

从现有工程的动量观测器和接触阻抗功能提取，保留数值算法，不包含机器人模型、URDF、关节名称、固定自由度、左右臂设置、ROS、Pinocchio、SDK 或硬件通信。唯一依赖为 Eigen3，使用 C++17；没有 `.git` 或其他 Git 文件。

## 文件与调用

| 文件 | 职责 |
| --- | --- |
| `include/force_control/momentum_observer.hpp` | 原始反馈有效性、新反馈序号检查、动量残差递推 |
| `include/force_control/contact_math.hpp` | 反力拟合、等效反力、方向锚点、单向弹簧、接触阻尼、增量限幅 |
| `include/force_control/impedance.hpp` | 接触进入/保持/退出、速度门限、许可检查，以及上述计算的组合 |
| `include/force_control/types.hpp` | 通用向量、矩阵和时间类型 |
| `example.cpp` | 可运行的接入示例与数值自检；全部使用人工构造数据 |

典型调用顺序：`observer.update(raw, now)` → 将 `observer.estimate()` 和几何接口结果填入 `ImpedanceInput` → `impedance.update(input, now)` → `addLimitedFeedback(...)`。控制线程调用这些函数即可；模块不启动线程、定时器或发布任务。重复反馈不重复积分，也不调用动力学接口。

阻抗配置默认 `enabled=false`，调用方显式开启并持续提供有效 `following` 许可。观测器的计算没有额外开关。

## 需要调用方提供的接口

**动力学回调**：构造 `MomentumObserver(dof, dynamics)` 时传入：

```cpp
bool dynamics(const Vector& q, const Vector& dq, Matrix& mass, Vector& bias);
```

回调写入当前原始 `q/dq` 下的质量矩阵 `mass` 和已知偏置力矩 `bias`，成功返回 `true`。本项目不实现模型计算。`bias` 的约定与原工程一致：包含重力、速度相关项及已建模的粘滞阻尼；不要另行重复扣除这些项。电机力矩和模型必须使用一致的关节顺序、符号和单位。

**运动学接口**：调用方填入 `Kinematics`，无需继承任何类：

- `tcp_position_error`：同步目标状态与实际状态的控制点位置之差。
- `source_jacobian`：实际源状态的 `6×源自由度` 雅可比，前三行为平移，后三行为旋转。
- `position`、`jacobian`、`target_time`：最新目标端控制点位置、`3×目标自由度` 平移雅可比和状态时间。
- `ImpedanceInput::target_velocity`：对应目标端关节速度，参与接触阻尼。

雅可比采用控制点处的世界对齐表达；目标位置、目标雅可比和最终等效反力均使用同一目标基座坐标轴。源端雅可比的线力与力矩使用同一源端坐标轴。控制点位置和雅可比必须描述同一点。

**通道与映射配置**均由调用方指定，没有原机械臂的内置排列：

- `torque_mapping`：`目标自由度×源自由度` 的力矩映射矩阵，包含对应关系和符号。
- `independent_gates`：独立固定力矩门限；任一指定通道超过其门限即可满足独立条件。
- `amplitude_channels`：取残差绝对值最大值，用于动态进入门限和固定保持门限。
- `trend_channels`：进入时要求各指定通道连续两帧残差绝对值分别非递减。
- `speed_weights`：速度权重，零表示忽略；速度指标为 `max(abs(dq)*weights)`。
- `damping`、`torque_scale`：目标端每轴接触阻尼和反馈缩放。
- 电机峰值 `peak`、软上限 `ceiling`、原有前馈 `feedforward` 和被动控制力矩 `passive_torque`：仅在调用 `addLimitedFeedback` 时传入，不内置电机参数。被动项例如 `Kd*(dq_cmd-dq)`。

默认算法参数保留增益 `30/s`、反馈有效期 `50 ms`、观测最大间隔 `100 ms`、接触输入有效期 `200 ms`、刚度各方向 `500 N/m`、方向接受位移 `5 mm`、方向修正窗口 `15 ms`。这些均可配置；示例中的自由度、单位矩阵、力矩和限值仅用于数值自检。

## 保留的计算

动量观测器使用 `p=M*dq`、`known=tau-bias`，按原实现递推：

```text
impulse      = dt/2 * (known_previous + known)
mass_impulse = (M - M_previous) * (dq + dq_previous)/2
innovation   = p - p_previous - impulse - mass_impulse
r            = (r_previous + gain*innovation)/(1 + gain*dt)
```

所有自由度均收到新序号才计算。首次输入只初始化，不给出有效估计；失效、过期、回退或观测间隔过长会复位。

接触进入要求：输入新鲜、固定保持门限成立、两帧各通道趋势成立、外力矩进入门限成立、位置误差超过门限。进入门限随最近速度峰值提高；保持阶段只检查固定力矩门限和新鲜性。方向来自“残差拟合线力 → 映射力矩 → 目标等效反力”，反馈幅值来自压入位移和刚度，不直接采用观测力幅值。

弹簧只抵抗锁定方向上的正压缩：`F=-n*(nᵀK*n)*max(0,nᵀ(p-p0))`，随后用 `JᵀF` 转为关节反馈。接触阻尼只在弹簧受压时启用。增量限幅沿用原式：

```text
h = max(0, min(min(peak,ceiling)-abs(feedforward+passive_torque),
               peak-abs(feedforward)))
added = clamp(requested, -h, h)
feedforward += added
```

## 接入边界

时间统一为同一单调时钟的纳秒值；不可混用墙上时间或不同设备的时钟。`command_time` 必须等于 `feedback_time`，调用方负责先配对状态，再计算对应几何量。模块没有复制 ROS 乱序消息缓存；相同观测时间不构成第二帧。目标控制状态和跟随许可也必须持续更新。每次许可重新开启会丢弃当拍旧输入，此后需要新状态和两帧新观测才能进入接触。

精简接口在输入失效时也清空观测趋势，恢复后重新积累两帧新鲜观测，不复用失效前的趋势缓存；这是相较原消息缓存处理更保守的恢复方式。速度向量任一分量非有限时同样清除反馈。时间窗口使用整数纳秒比较，避免浮点秒在精确窗口边界的舍入误差。

一个 `ContactImpedance` 对应一个源接触与一个目标控制点。多源、多目标的分发、同源拟合缓存，以及任一目标卸载后同步清除同源其他目标，由宿主协调；不内置双臂拓扑。可直接使用 `contact_math.hpp` 的函数复用一次拟合结果。

输出只是新增力矩。无效、过期、许可撤销或异常时，阻抗模块清除接触并输出零增量。实际命令发送、原有重力/摩擦/被动阻尼的生成、发送失败后的撤回重试，均属于宿主控制器职责；模块不代表硬件已经撤回。需要独立遥操阻尼时，宿主计算 `-B*dq`，先调用一次增量限幅，再追加接触反馈。

## 构建与运行

```bash
cmake -S /home/woan/k7k7/007 -B /tmp/force_control_build
cmake --build /tmp/force_control_build
/tmp/force_control_build/example
```

也可将 `include` 加入自己的工程，仅使用头文件。示例不加载模型，不启动 ROS，不连接设备。
