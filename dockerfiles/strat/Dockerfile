# Build from the repo root, so that requirements.txt is available:
# docker build -t strat:latest -f dockerfiles/strat/Dockerfile .
FROM python:3.14.11

COPY requirements.txt /opt/requirements.txt

RUN pip install --upgrade pip && pip install -r /opt/requirements.txt

WORKDIR /opt

ENTRYPOINT ["/bin/bash"]
