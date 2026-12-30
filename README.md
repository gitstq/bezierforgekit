# BezierForgeKit

零依赖 Python 贝塞尔曲线工具：支持任意阶二维贝塞尔曲线，提供求值、de Casteljau 算法、分割/细分、升阶、导数与曲率、弧长近似、紧致包围盒、SVG path 生成与命令行工具。仅使用 Python 标准库。

> 注：原名 BezierKit 已被占用，故改用变体名 BezierForgeKit。

## 功能

- **求值**：`evaluate`（Bernstein 多项式）与 `de_casteljau`（de Casteljau 算法，含中间层 `de_casteljau_levels`）
- **分割与升阶**：`split` 在任意 t 处分割、`subdivide` 递归中点细分、`elevate_degree` 升阶（形状不变）
- **微分几何**：`derivative`（任意阶）、`tangent` 单位切向量、`normal` 单位法向量、`curvature` 有符号曲率
- **弧长**：`arc_length` 自适应 Simpson 积分近似、`t_at_length` / `point_at_length` 按弧长定位
- **包围盒**：`control_bbox` 控制多边形包围盒、`tight_bbox` 曲线紧致包围盒
- **SVG**：`svg_path`（1 阶 L、2 阶 Q、3 阶 C、高阶折线采样）、`svg_document` 完整 SVG 文档（可选控制多边形）
- **采样与解析**：`sample` 等距（按 t）采样、`parse_points` 解析 `"0,0 10,20 30,0"` 格式

## 快速开始

```python
import bezierforgekit as bf

cubic = [(0, 0), (0, 10), (10, 10), (10, 0)]
print(bf.evaluate(cubic, 0.5))        # (5.0, 7.5)
print(bf.arc_length(cubic))           # 约 20.0
print(bf.svg_path(cubic))             # M0,0 C0,10 10,10 10,0
left, right = bf.split(cubic, 0.5)    # 两条三次子曲线
print(bf.tight_bbox(cubic))           # (0.0, 0.0, 10.0, 7.5)
```

## 命令行

```bash
python3 -m bezierforgekit eval "0,0 5,10 10,0" 0.5
python3 -m bezierforgekit sample "0,0 0,10 10,10 10,0" -n 11
python3 -m bezierforgekit length "0,0 0,10 10,10 10,0"
python3 -m bezierforgekit svg "0,0 0,10 10,10 10,0" --document --control
python3 -m bezierforgekit split "0,0 5,10 10,0" 0.5
python3 -m bezierforgekit elevate "0,0 5,10 10,0" --times 2
python3 -m bezierforgekit bbox "0,0 5,10 10,0"
python3 -m bezierforgekit derivative "0,0 5,10 10,0" 0.5
```

## 测试

```bash
python3 -m unittest discover -s tests -v
```

共 43 个 unittest，覆盖求值、导数/曲率、分割/升阶保形、弧长、包围盒、SVG 与 CLI。

## 许可证

MIT，见 [LICENSE](LICENSE)。
