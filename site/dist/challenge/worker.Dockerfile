# Longevidence Challenge sandbox image. Built on your machine by https://longevidence.org/challenge/go
#
# Each CLI you pick runs in its own container from this image. Inside, the agent has full use of the
# container (root via sudo, any package, the GPU if passed in). Outside, it sees nothing of your machine:
# the launcher mounts only a Docker volume as its home folder and, for Codex and Claude Code, your
# existing login file.
FROM node:22-bookworm

# Tools a research task commonly needs, plus gnome-keyring and dbus: Antigravity stores its login in a
# Linux keyring, so each container gets its own private one (kept in its volume, never your keychain).
RUN apt-get update && apt-get install -y --no-install-recommends \
      python3 python3-pip python3-venv python3-dev build-essential git curl wget ca-certificates \
      jq unzip sudo ripgrep gnome-keyring dbus-x11 libsecret-1-0 \
 && rm -rf /var/lib/apt/lists/*

# The four agent CLIs: Codex, Claude Code and OpenCode from npm, Antigravity from Google's installer.
RUN npm install -g @openai/codex @anthropic-ai/claude-code opencode-ai \
 && curl -fsSL https://antigravity.google/cli/install.sh | HOME=/opt/agy bash \
 && chmod -R a+rX /opt/agy && ln -s /opt/agy/.local/bin/agy /usr/local/bin/agy

# The launcher runs containers as your user id so the shared login file stays yours. Let any id use
# sudo and add itself to /etc/passwd, and let it write the home folder.
RUN echo 'ALL ALL=(ALL) NOPASSWD:ALL' > /etc/sudoers.d/all \
 && chmod 666 /etc/passwd /etc/group \
 && mkdir -p /home/lc/.codex /home/lc/.claude && chmod 1777 /home/lc /home/lc/.codex /home/lc/.claude

# Every command in the container starts here: name your user id, start the private keyring, then run
# the command (the worker, or a CLI's sign-in).
RUN printf '%s\n' \
      '#!/bin/sh' \
      'id -un >/dev/null 2>&1 || echo "lc:x:$(id -u):$(id -g)::/home/lc:/bin/bash" >> /etc/passwd' \
      'mkdir -p "$HOME/.cache" "$HOME/.local/share/keyrings"' \
      'eval "$(dbus-launch --sh-syntax)"' \
      'eval "$(printf "\n" | gnome-keyring-daemon --unlock --components=secrets 2>/dev/null)"' \
      'export DBUS_SESSION_BUS_ADDRESS GNOME_KEYRING_CONTROL' \
      'exec "$@"' > /usr/local/bin/lc-session \
 && chmod 755 /usr/local/bin/lc-session

ENV HOME=/home/lc PIP_BREAK_SYSTEM_PACKAGES=1 PATH=/home/lc/.local/bin:$PATH \
    NVIDIA_VISIBLE_DEVICES=all NVIDIA_DRIVER_CAPABILITIES=compute,utility
WORKDIR /home/lc
ENTRYPOINT ["/usr/local/bin/lc-session"]

# Default command: fetch the current worker (https://longevidence.org/challenge/worker.py) and run it.
# It claims a task, runs your agent on it, submits the result and claims the next until stopped.
CMD ["sh", "-c", "curl -fsSL \"${LC_BASE:-https://longevidence.org}/challenge/worker.py\" -o /tmp/worker.py && exec python3 /tmp/worker.py --base \"${LC_BASE:-https://longevidence.org}\""]
