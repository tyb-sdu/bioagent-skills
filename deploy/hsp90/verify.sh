#!/usr/bin/env bash
set -euo pipefail

usage() {
    printf '%s\n' \
        '用法：bash deploy/hsp90/verify.sh [--deploy | --check-only]' \
        '  --deploy      构建并启动工作台，随后用公开 2XHT 案例验收' \
        '  --check-only  检查已运行的网页和 MCP，无需启动计算' \
        '  默认          对已运行的工作台执行完整验收'
}

if [[ $# -gt 1 ]]; then
    usage >&2
    exit 2
fi
mode=
case "${1:-}" in
    '') ;;
    --deploy | --check-only) mode="$1" ;;
    --help | -h) usage; exit 0 ;;
    *) usage >&2; exit 2 ;;
esac

directory="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
compose=(docker compose -f "$directory/compose.yaml")
if ! "${compose[@]}" version >/dev/null; then
    printf '%s\n' '请在自有 Linux 服务器安装 Docker Engine 和 Compose v2。' >&2
    exit 1
fi

if [[ "$mode" == '--deploy' ]]; then
    printf '%s\n' '正在构建工作台并等待服务就绪。' >&2
    if ! "${compose[@]}" up --build -d --wait --wait-timeout 90 >&2; then
        printf '%s\n' '启动失败。请查看 docker compose ps 和 logs，检查服务器 8765 端口及 Docker 权限。' >&2
        exit 1
    fi
fi

check=(python /opt/bioagent/verify.py)
if [[ "$mode" == '--check-only' ]]; then
    check+=(--check-only)
fi
if ! "${compose[@]}" exec -T workbench "${check[@]}"; then
    printf '%s\n' '验收失败。若工作台尚未启动或镜像缺少验收程序，请用 --deploy 构建并启动。' >&2
    exit 1
fi
