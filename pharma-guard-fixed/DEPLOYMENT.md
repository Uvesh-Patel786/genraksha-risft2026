# 🚀 PharmaGuard — Deployment Guide

> Your app is a **Flask full-stack app** — the Python backend also serves the HTML frontend as static files. So you only need to deploy **one service**.

---

## ✅ Files Added for Deployment

| File | Purpose |
|---|---|
| `Dockerfile` | Universal container for any platform |
| `Procfile` | For Railway / Heroku |
| `render.yaml` | For Render auto-config |
| `railway.json` | For Railway auto-config |
| `runtime.txt` | Python version pinning |

---

## 🔑 Required Environment Variable

Before deploying on ANY platform, you need:

```
ANTHROPIC_API_KEY=your_actual_api_key_here
```

Get it from: https://console.anthropic.com/

---

## 🥇 Option 1: Deploy on Railway (Recommended — Free Tier)

1. Go to [railway.app](https://railway.app) and sign up with GitHub
2. Click **"New Project"** → **"Deploy from GitHub repo"**
3. Select your repository (push this project to GitHub first)
4. Railway will auto-detect `railway.json` and `Dockerfile`
5. Go to your service → **"Variables"** tab → Add:
   ```
   ANTHROPIC_API_KEY = your_api_key_here
   ```
6. Click **Deploy** — your app will be live in ~2 minutes!
7. Railway gives you a public URL like: `https://pharma-guard.up.railway.app`

---

## 🥈 Option 2: Deploy on Render (Free Tier)

1. Go to [render.com](https://render.com) and sign up with GitHub
2. Click **"New"** → **"Web Service"**
3. Connect your GitHub repo
4. Render auto-detects `render.yaml` — confirm settings:
   - **Root Directory:** `backend`
   - **Build Command:** `pip install -r requirements.txt`
   - **Start Command:** `gunicorn --bind 0.0.0.0:$PORT --workers 2 --timeout 120 app:app`
   - **Environment:** `Python 3`
5. Under **"Environment Variables"** → Add:
   ```
   ANTHROPIC_API_KEY = your_api_key_here
   ```
6. Click **"Create Web Service"** — live in ~3 minutes!
7. Your URL: `https://pharma-guard.onrender.com`

---

## 🥉 Option 3: Deploy on Heroku

1. Install Heroku CLI: https://devcenter.heroku.com/articles/heroku-cli
2. Run these commands:
   ```bash
   heroku login
   heroku create pharma-guard-app
   heroku config:set ANTHROPIC_API_KEY=your_api_key_here
   heroku config:set FLASK_ENV=production
   git push heroku main
   heroku open
   ```

---

## 🐳 Option 4: Deploy with Docker (Any VPS/Cloud)

```bash
# Build the image
docker build -t pharma-guard .

# Run the container
docker run -d \
  -p 5000:5000 \
  -e ANTHROPIC_API_KEY=your_api_key_here \
  -e FLASK_ENV=production \
  --name pharma-guard \
  pharma-guard

# App is live at http://localhost:5000
```

For a VPS (DigitalOcean, AWS EC2, etc.):
- Push image to Docker Hub or deploy files to server
- Run the docker command above
- Configure Nginx as reverse proxy on port 80

---

## 📁 Push to GitHub First (Required for Railway/Render)

```bash
# In your project root
git init
git add .
git commit -m "Initial commit - PharmaGuard"
git remote add origin https://github.com/YOUR_USERNAME/pharma-guard.git
git push -u origin main
```

---

## 🧪 Test Your Deployment

Once deployed, test these endpoints:

```
GET  https://your-app-url.com/           → Frontend UI
GET  https://your-app-url.com/api/health → {"status": "ok"}
GET  https://your-app-url.com/api/drugs  → Supported drugs list
POST https://your-app-url.com/api/analyze → VCF analysis
```

---

## ⚠️ Important Notes

- The `ANTHROPIC_API_KEY` is **required** — without it the AI explanation feature won't work
- The free tier of Render **spins down after 15 min inactivity** — first request may be slow
- Railway free tier gives **$5/month credit** which is enough for a demo app
- Your frontend is served directly by Flask — no separate frontend deployment needed!
