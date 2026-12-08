"""The daily cleanup Vercel Cron calls: who may run it, and what it removes."""
from __future__ import annotations

import datetime as dt
import os
import time

import pytest
from fastapi.testclient import TestClient

from app import config, storage
from app.main import app
from tests.fakes import FakeBlob, use_blob

OLD, NEW = "a" * 24, "b" * 24


@pytest.fixture(autouse=True)
def _fresh_backend():
    storage.reset()
    yield
    storage.reset()


@pytest.fixture
def client():
    return TestClient(app)


def _aged_store(days_old: int) -> FakeBlob:
    fake = FakeBlob({f"microverse/{OLD}/bundle.zip": b"old",
                     f"microverse/{NEW}/bundle.zip": b"new"})
    fake.uploaded[f"microverse/{OLD}/bundle.zip"] -= dt.timedelta(days=days_old)
    return fake


def test_the_route_refuses_without_a_secret_configured(client, monkeypatch):
    monkeypatch.delenv("CRON_SECRET", raising=False)
    assert client.get("/api/cron/purge").status_code == 401
    assert client.get("/api/cron/purge", headers={"Authorization": "Bearer "}).status_code == 401


def test_the_route_refuses_the_wrong_secret(client, monkeypatch):
    monkeypatch.setenv("CRON_SECRET", "right")
    wrong = {"Authorization": "Bearer wrong"}
    assert client.get("/api/cron/purge", headers=wrong).status_code == 401


def test_the_sweep_removes_only_objects_past_retention(client, monkeypatch, tmp_path):
    fake = _aged_store(days_old=8)
    use_blob(monkeypatch, fake, tmp_path)
    monkeypatch.setattr(config, "RETENTION_DAYS", 7)
    monkeypatch.setenv("CRON_SECRET", "right")
    response = client.get("/api/cron/purge", headers={"Authorization": "Bearer right"})
    assert response.status_code == 200
    body = response.json()
    assert body["objects_swept"] == 1 and body["retention_days"] == 7
    assert list(fake.objects) == [f"microverse/{NEW}/bundle.zip"]


def test_the_local_sweep_removes_old_job_directories(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "STORAGE_BACKEND", "local")
    monkeypatch.setattr(config, "JOBS_DIR", tmp_path)
    for token in (OLD, NEW):
        (tmp_path / token).mkdir()
        (tmp_path / token / "bundle.zip").write_bytes(b"x")
    week_ago = time.time() - 8 * 86400
    os.utime(tmp_path / OLD / "bundle.zip", (week_ago, week_ago))
    (tmp_path / "not-a-job").mkdir()
    storage.reset()
    assert storage.sweep(time.time() - 7 * 86400) == 1
    assert sorted(p.name for p in tmp_path.iterdir()) == [NEW, "not-a-job"]


def test_vercel_calls_the_cleanup_once_a_day_with_get():
    """The route is a GET; a Vercel Schedule defaults to POST, and a leftover `crons`
    entry beside it would run the cleanup twice."""
    import json

    manifest = json.loads((config.BASE_DIR / "vercel.json").read_text(encoding="utf-8"))
    assert "crons" not in manifest
    job = manifest["schedules"]["daily-cleanup"]
    assert job == {"schedule": "30 2 * * *", "path": "/api/cron/purge", "requestMethod": "GET"}
    assert any(getattr(r, "path", None) == job["path"] and "GET" in r.methods for r in app.routes)
