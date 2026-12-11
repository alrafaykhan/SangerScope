# SangerScope for a laboratory server:
#   docker build -t sangerscope .
#   docker run -d -p 8501:8501 -v sangerscope-data:/data --name sangerscope sangerscope
# then open http://SERVER:8501 in a browser. The history, the lab settings and the downloaded reference sets
# are kept in the volume mounted at /data. Put the server behind your institution's login (for example a reverse
# proxy with authentication): SangerScope itself has no user accounts.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 PIP_NO_CACHE_DIR=1 \
    SANGERSCOPE_HOME=/data SANGERSCOPE_REFERENCE_DIR=/app/reference SANGERSCOPE_NO_UPDATE_CHECK=1
WORKDIR /app
COPY pyproject.toml README.md LICENSE NOTICE Terms_of_use.txt ./
COPY sangerscope ./sangerscope
RUN pip install .
COPY reference ./reference
RUN useradd --create-home --uid 1000 sangerscope && mkdir -p /data && chown sangerscope /data
USER sangerscope
VOLUME /data
EXPOSE 8501
HEALTHCHECK CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8501/_stcore/health')" || exit 1
CMD ["sangerscope", "app", "--no-browser", "--address", "0.0.0.0", "--port", "8501"]
