# BezierForgeKit

零依賴 Python 貝茲曲線工具：支援任意階二維貝茲曲線，提供求值、de Casteljau 演算法、分割/細分、升階、導數與曲率、弧長近似、緊致包圍盒、SVG path 生成與命令列工具。僅使用 Python 標準函式庫。

> 註：原名 BezierKit 已被占用，故改用變體名 BezierForgeKit。

## 功能

- **求值**：`evaluate`（Bernstein 多項式）與 `de_casteljau`（de Casteljau 演算法，含中間層 `de_casteljau_levels`）
- **分割與升階**：`split` 在任意 t 處分割、`subdivide` 遞迴中點細分、`elevate_degree` 升階（形狀不變）
- **微分幾何**：`derivative`（任意階）、`tangent` 單位切向量、`normal` 單位法向量、`curvature` 有號曲率
- **弧長**：`arc_length` 自適應 Simpson 積分近似、`t_at_length` / `point_at_length` 按弧長定位
- **包圍盒**：`control_bbox` 控制多邊形包圍盒、`tight_bbox` 曲線緊致包圍盒
- **SVG**：`svg_path`（1 階 L、2 階 Q、3 階 C、高階折線採樣）、`svg_document` 完整 SVG 文件（可選控制多邊形）
- **採樣與解析**：`sample` 等距（按 t）採樣、`parse_points` 解析 `"0,0 10,20 30,0"` 格式

## 快速開始

```python
import bezierforgekit as bf

cubic = [(0, 0), (0, 10), (10, 10), (10, 0)]
print(bf.evaluate(cubic, 0.5))        # (5.0, 7.5)
print(bf.arc_length(cubic))           # 約 20.0
print(bf.svg_path(cubic))             # M0,0 C0,10 10,10 10,0
left, right = bf.split(cubic, 0.5)    # 兩條三次子曲線
print(bf.tight_bbox(cubic))           # (0.0, 0.0, 10.0, 7.5)
```

## 命令列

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

## 測試

```bash
python3 -m unittest discover -s tests -v
```

共 43 個 unittest，涵蓋求值、導數/曲率、分割/升階保形、弧長、包圍盒、SVG 與 CLI。

## 授權

MIT，見 [LICENSE](LICENSE)。
