# Longevidence Challenge worker image. Built on your machine by https://longevidence.org/challenge/go
# The agent gets full use of this container (root via sudo, any package, the GPU if passed in)
# and sees nothing of your machine except the login file the launcher mounts.
FROM node:22-bookworm
RUN apt-get update && apt-get install -y --no-install-recommends \
      python3 python3-pip python3-venv python3-dev build-essential git curl wget ca-certificates \
      jq unzip sudo ripgrep \
 && rm -rf /var/lib/apt/lists/* \
 && npm install -g @openai/codex @anthropic-ai/claude-code \
 && echo 'ALL ALL=(ALL) NOPASSWD:ALL' > /etc/sudoers.d/all \
 && chmod 666 /etc/passwd /etc/group \
 && mkdir -p /home/lc/.codex /home/lc/.claude && chmod 1777 /home/lc /home/lc/.codex /home/lc/.claude
ENV HOME=/home/lc PIP_BREAK_SYSTEM_PACKAGES=1 PATH=/home/lc/.local/bin:$PATH \
    NVIDIA_VISIBLE_DEVICES=all NVIDIA_DRIVER_CAPABILITIES=compute,utility
WORKDIR /home/lc
# The launcher runs the container as your user id so the shared login file stays yours; give that id a name
# for sudo, then fetch the current worker on every start.
CMD id -un >/dev/null 2>&1 || echo "lc:x:$(id -u):$(id -g)::/home/lc:/bin/bash" >> /etc/passwd; \
    curl -fsSL "${LC_BASE:-https://longevidence.org}/challenge/worker.py" -o /tmp/worker.py \
 && exec python3 /tmp/worker.py --base "${LC_BASE:-https://longevidence.org}"
