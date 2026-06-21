# 网络配置说明

## 问题

本机位于中国大陆，GitHub HTTPS 直连超时。虽然本机运行 Clash/V2Ray 代理（`127.0.0.1:7897`），且 git 全局已配置 `http.proxy` / `https.proxy`，但 `git push` 到 HTTPS remote 时 **代理不生效**，直接尝试连接 `github.com:443` 导致超时。

## 解决方案

**改用 SSH 协议连接 GitHub。** SSH 不走 HTTP 代理链路，直接连接可用。

```bash
# 检查当前 remote URL
git remote -v

# 如果是 HTTPS，改为 SSH
git remote set-url origin git@github.com:Eric-YHS/IMC.git
```

## 验证方法

```bash
# 测试 SSH 连接 GitHub
ssh -T git@github.com
# 预期输出: Hi Eric-YHS! You've successfully authenticated...

# 测试 push
git push origin main
```

## 其他备选方案（未采用）

| 方案 | 状态 | 原因 |
|------|------|------|
| HTTPS + http.proxy | ❌ 不生效 | git 未把代理应用于 HTTPS 连接 |
| HTTPS + 直连 | ❌ 超时 | 本机网络无法直连 GitHub |
| SSH | ✅ 可用 | 直接连接，无需代理 |

## 日期

2026-06-21 确认并记录。
