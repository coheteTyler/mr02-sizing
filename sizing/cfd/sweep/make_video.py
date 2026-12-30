"""Encode rendered PNG frames into an H.264 MP4 with ffmpeg (or imageio-ffmpeg fallback).

  python3 make_video.py FRAMES_DIR OUT.mp4 [--fps 20] [--hold 2.0] [--pattern frame_%04d.png]

If neither system ffmpeg nor imageio-ffmpeg is available, the PNG frames are left
as they are and the script exits with code 3 (not an error for the sweep; it
records "frames only").
Works on Linux, WSL, and Windows.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


def find_ffmpeg(explicit: str | None = None) -> str | None:
    if explicit:
        return explicit
    exe = shutil.which("ffmpeg")
    if exe:
        return exe
    try:
        import imageio_ffmpeg  # type: ignore
        return imageio_ffmpeg.get_ffmpeg_exe()
    except Exception:
        return None


def encode(frames_dir, out_mp4, fps=20, hold_s=2.0, pattern="frame_%04d.png", ffmpeg=None):
    frames_dir = Path(frames_dir)
    frames = sorted(frames_dir.glob(pattern.replace("%04d", "*")))
    if not frames:
        raise FileNotFoundError(f"no frames matching {pattern} in {frames_dir}")
    exe = find_ffmpeg(ffmpeg)
    if not exe:
        return {"encoded": False, "reason": "ffmpeg not found (nor imageio-ffmpeg); PNG frames kept", "frames": len(frames)}
    cmd = [exe, "-y", "-loglevel", "error", "-framerate", str(fps), "-i", str(frames_dir / pattern)]
    vf = "format=yuv420p"
    if hold_s > 0:
        vf = f"tpad=stop_mode=clone:stop_duration={hold_s}," + vf
    cmd += ["-vf", vf, "-c:v", "libx264", "-preset", "slow", "-crf", "20", "-r", str(fps),
            "-movflags", "+faststart", str(out_mp4)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        return {"encoded": False, "reason": f"ffmpeg failed ({p.returncode}): {p.stderr[-500:]}", "frames": len(frames)}
    return {"encoded": True, "frames": len(frames), "mp4": str(out_mp4), "bytes": Path(out_mp4).stat().st_size, "ffmpeg": exe}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("frames_dir")
    ap.add_argument("out_mp4")
    ap.add_argument("--fps", type=int, default=20)
    ap.add_argument("--hold", type=float, default=2.0)
    ap.add_argument("--pattern", default="frame_%04d.png")
    ap.add_argument("--ffmpeg", default=None)
    a = ap.parse_args(argv)
    res = encode(a.frames_dir, a.out_mp4, a.fps, a.hold, a.pattern, a.ffmpeg)
    print(res)
    return 0 if res["encoded"] else 3


if __name__ == "__main__":
    sys.exit(main())
