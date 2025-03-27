"""
Animations module for the protein structure analysis application.
This module provides playful loading animations with scientific mascots.
"""

import streamlit as st
import time
import base64
from typing import List, Optional, Callable, Any

# Futuristic DNA helix animation
DNA_HELIX_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <defs>
    <linearGradient id="dnaGradient1" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#0080FF" stop-opacity="0.7"/>
    </linearGradient>
    
    <linearGradient id="dnaGradient2" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#00FFFF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#00BFFF" stop-opacity="0.7"/>
    </linearGradient>
    
    <filter id="dnaGlow" x="-30%" y="-30%" width="160%" height="160%">
      <feGaussianBlur stdDeviation="2" result="blur"/>
      <feComposite in="SourceGraphic" in2="blur" operator="over"/>
    </filter>
    
    <radialGradient id="nodeGlow" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
      <stop offset="0%" stop-color="#FFFFFF" stop-opacity="1"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.5"/>
    </radialGradient>
  </defs>
  
  <style>
    .dna-helix {
      stroke-dasharray: 20;
      animation: dash 2s linear infinite;
      filter: url(#dnaGlow);
    }
    .dna-ladder1 {
      animation: rotate 3s linear infinite;
    }
    .dna-ladder2 {
      animation: rotate 3s linear infinite reverse;
    }
    .data-node {
      animation: pulse 2s infinite alternate;
    }
    .data-node:nth-child(odd) {
      animation-delay: 0.5s;
    }
    .data-beam {
      animation: beam 3s infinite alternate;
      stroke-dasharray: 5;
    }
    @keyframes beam {
      0% { stroke-dashoffset: 0; opacity: 0.3; }
      100% { stroke-dashoffset: 30; opacity: 0.8; }
    }
    @keyframes pulse {
      0% { r: 3; opacity: 0.7; }
      100% { r: 3.5; opacity: 1; }
    }
    @keyframes dash {
      to {
        stroke-dashoffset: 40;
      }
    }
    @keyframes rotate {
      from {
        transform: rotate(0deg);
      }
      to {
        transform: rotate(360deg);
      }
    }
  </style>
  
  <!-- Background digital pattern -->
  <rect x="0" y="0" width="120" height="120" fill="rgba(16, 24, 32, 0)" />
  <g opacity="0.1">
    <path d="M10,60 L110,60" stroke="#00FFFF" stroke-width="0.5" />
    <path d="M60,10 L60,110" stroke="#00FFFF" stroke-width="0.5" />
    <circle cx="60" cy="60" r="40" fill="none" stroke="#00FFFF" stroke-width="0.5" />
  </g>
  
  <g transform="translate(60, 60)">
    <!-- Glowing DNA helixes -->
    <path class="dna-helix" d="M0,-50 C 20,-30 -20,30 0,50" fill="none" stroke="url(#dnaGradient1)" stroke-width="2"/>
    <path class="dna-helix" d="M0,-50 C -20,-30 20,30 0,50" fill="none" stroke="url(#dnaGradient2)" stroke-width="2"/>
    
    <!-- DNA data beams -->
    <g opacity="0.7">
      <path class="data-beam" d="M-15,-40 L15,-40" stroke="#00FFFF" stroke-width="1"/>
      <path class="data-beam" d="M-15,-20 L15,-20" stroke="#00FFFF" stroke-width="1"/>
      <path class="data-beam" d="M-15,0 L15,0" stroke="#00FFFF" stroke-width="1"/>
      <path class="data-beam" d="M-15,20 L15,20" stroke="#00FFFF" stroke-width="1"/>
      <path class="data-beam" d="M-15,40 L15,40" stroke="#00FFFF" stroke-width="1"/>
    </g>
    
    <!-- DNA ladders (base pairs) with modern styling -->
    <g class="dna-ladder1">
      <line x1="-12" y1="-40" x2="12" y2="-40" stroke="#00BFFF" stroke-width="1" opacity="0.7"/>
      <line x1="-12" y1="-20" x2="12" y2="-20" stroke="#00FFFF" stroke-width="1" opacity="0.7"/>
      <line x1="-12" y1="0" x2="12" y2="0" stroke="#00BFFF" stroke-width="1" opacity="0.7"/>
      <line x1="-12" y1="20" x2="12" y2="20" stroke="#00FFFF" stroke-width="1" opacity="0.7"/>
      <line x1="-12" y1="40" x2="12" y2="40" stroke="#00BFFF" stroke-width="1" opacity="0.7"/>
    </g>
    
    <!-- Glowing data nodes -->
    <g class="dna-ladder2" filter="url(#dnaGlow)">
      <circle class="data-node" cx="-12" cy="-40" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="12" cy="-40" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="-12" cy="-20" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="12" cy="-20" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="-12" cy="0" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="12" cy="0" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="-12" cy="20" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="12" cy="20" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="-12" cy="40" r="3" fill="url(#nodeGlow)"/>
      <circle class="data-node" cx="12" cy="40" r="3" fill="url(#nodeGlow)"/>
    </g>
  </g>
</svg>
'''

# Futuristic Protein folding animation
PROTEIN_FOLDING_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <defs>
    <linearGradient id="proteinGradient1" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.7"/>
    </linearGradient>
    
    <linearGradient id="proteinGradient2" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#0080FF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#00BFFF" stop-opacity="0.7"/>
    </linearGradient>
    
    <filter id="proteinGlow" x="-30%" y="-30%" width="160%" height="160%">
      <feGaussianBlur stdDeviation="2" result="blur"/>
      <feComposite in="SourceGraphic" in2="blur" operator="over"/>
    </filter>
    
    <radialGradient id="aminoGlow" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
      <stop offset="0%" stop-color="#FFFFFF" stop-opacity="1"/>
      <stop offset="100%" stop-color="#00BFFF" stop-opacity="0.7"/>
    </radialGradient>
    
    <radialGradient id="sideChainGlow" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
      <stop offset="0%" stop-color="#FFFFFF" stop-opacity="1"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.7"/>
    </radialGradient>
  </defs>
  
  <style>
    .amino-acid {
      animation: pulse 2s infinite alternate;
      filter: url(#proteinGlow);
    }
    .bond {
      animation: dash 3s linear infinite;
      stroke-dasharray: 4;
      filter: url(#proteinGlow);
    }
    .side-chain {
      animation: glow 2s infinite alternate;
      stroke-dasharray: 4;
    }
    .folding {
      animation: fold 6s ease-in-out infinite alternate;
    }
    .data-point {
      animation: blink 1.5s infinite alternate;
    }
    .data-point:nth-child(odd) {
      animation-delay: 0.5s;
    }
    .scan-line {
      animation: scan 2s linear infinite;
      opacity: 0.7;
    }
    @keyframes scan {
      0% { transform: translateY(-40px); opacity: 0.1; }
      50% { opacity: 0.7; }
      100% { transform: translateY(40px); opacity: 0.1; }
    }
    @keyframes blink {
      0% { opacity: 0.3; r: 1; }
      100% { opacity: 1; r: 1.5; }
    }
    @keyframes glow {
      0% { opacity: 0.6; }
      100% { opacity: 1; }
    }
    @keyframes pulse {
      0% {
        r: 5;
        opacity: 0.7;
      }
      100% {
        r: 6;
        opacity: 1;
      }
    }
    @keyframes dash {
      to {
        stroke-dashoffset: 8;
      }
    }
    @keyframes fold {
      0% {
        transform: rotate(0deg) scale(0.9);
      }
      100% {
        transform: rotate(180deg) scale(1);
      }
    }
  </style>
  
  <!-- Background grid pattern -->
  <g opacity="0.1">
    <path d="M20,60 H100" stroke="#00FFFF" stroke-width="0.5" />
    <path d="M60,20 V100" stroke="#00FFFF" stroke-width="0.5" />
    <circle cx="60" cy="60" r="30" fill="none" stroke="#00FFFF" stroke-width="0.5" />
  </g>
  
  <!-- Scanning effect -->
  <line class="scan-line" x1="20" y1="60" x2="100" y2="60" stroke="#00FFFF" stroke-width="0.5" />
  
  <!-- Protein backbone with folding animation -->
  <g class="folding" transform-origin="60 60">
    <!-- Main protein chain -->
    <path d="M30,30 Q45,35 60,50 T90,80" fill="none" stroke="url(#proteinGradient1)" stroke-width="2.5" class="bond"/>
    
    <!-- Data points along protein -->
    <circle class="data-point" cx="38" cy="33" r="1" fill="#FFFFFF"/>
    <circle class="data-point" cx="52" cy="42" r="1" fill="#FFFFFF"/>
    <circle class="data-point" cx="68" cy="58" r="1" fill="#FFFFFF"/>
    <circle class="data-point" cx="82" cy="72" r="1" fill="#FFFFFF"/>
    
    <!-- Amino acids with glowing effect -->
    <circle cx="30" cy="30" r="5" fill="url(#aminoGlow)" class="amino-acid"/>
    <circle cx="45" cy="35" r="5" fill="url(#aminoGlow)" class="amino-acid"/>
    <circle cx="60" cy="50" r="5" fill="url(#aminoGlow)" class="amino-acid"/>
    <circle cx="75" cy="65" r="5" fill="url(#aminoGlow)" class="amino-acid"/>
    <circle cx="90" cy="80" r="5" fill="url(#aminoGlow)" class="amino-acid"/>
    
    <!-- Side chains with futuristic styling -->
    <line x1="30" y1="30" x2="25" y2="20" stroke="#00FFFF" stroke-width="1.5" class="side-chain"/>
    <circle cx="25" cy="20" r="3" fill="url(#sideChainGlow)" class="amino-acid"/>
    
    <line x1="60" y1="50" x2="70" y2="45" stroke="#00FFFF" stroke-width="1.5" class="side-chain"/>
    <circle cx="70" cy="45" r="3" fill="url(#sideChainGlow)" class="amino-acid"/>
    
    <line x1="90" y1="80" x2="95" y2="90" stroke="#00FFFF" stroke-width="1.5" class="side-chain"/>
    <circle cx="95" cy="90" r="3" fill="url(#sideChainGlow)" class="amino-acid"/>
  </g>
</svg>
'''

# Futuristic Molecule spinning animation
MOLECULE_SPIN_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <defs>
    <radialGradient id="atomGradient1" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
      <stop offset="0%" stop-color="#FFFFFF" stop-opacity="1"/>
      <stop offset="100%" stop-color="#00BFFF" stop-opacity="0.7"/>
    </radialGradient>
    
    <radialGradient id="atomGradient2" cx="50%" cy="50%" r="50%" fx="50%" fy="50%">
      <stop offset="0%" stop-color="#FFFFFF" stop-opacity="1"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.7"/>
    </radialGradient>
    
    <filter id="atomGlow" x="-30%" y="-30%" width="160%" height="160%">
      <feGaussianBlur stdDeviation="3" result="blur"/>
      <feComposite in="SourceGraphic" in2="blur" operator="over"/>
    </filter>
    
    <linearGradient id="bondGradient" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.7"/>
    </linearGradient>
  </defs>
  
  <style>
    .molecule {
      animation: spin 12s linear infinite;
    }
    .molecule-inner {
      animation: reverse-spin 8s linear infinite;
    }
    .atom {
      animation: pulse 2s infinite alternate ease-in-out;
      filter: url(#atomGlow);
    }
    .bond {
      animation: glow 3s infinite alternate;
      stroke-dasharray: 12;
      animation: dash 8s linear infinite;
    }
    .electron {
      animation: electron-orbit 3s linear infinite;
    }
    .electron:nth-child(2) {
      animation-delay: 1s;
    }
    .electron:nth-child(3) {
      animation-delay: 2s;
    }
    .electron-path {
      opacity: 0.3;
    }
    .ring {
      animation: rotate 8s linear infinite;
      opacity: 0.3;
    }
    
    @keyframes electron-orbit {
      0% { transform: rotate(0deg) translate(18px) rotate(0deg); }
      100% { transform: rotate(360deg) translate(18px) rotate(-360deg); }
    }
    @keyframes glow {
      0% { opacity: 0.5; }
      100% { opacity: 1; }
    }
    @keyframes dash {
      to { stroke-dashoffset: 50; }
    }
    @keyframes spin {
      0% { transform: rotate(0deg) scale(1); }
      50% { transform: rotate(180deg) scale(0.95); }
      100% { transform: rotate(360deg) scale(1); }
    }
    @keyframes reverse-spin {
      0% { transform: rotate(0deg); }
      100% { transform: rotate(-360deg); }
    }
    @keyframes rotate {
      from { transform: rotate(0deg); }
      to { transform: rotate(360deg); }
    }
    @keyframes pulse {
      0% {
        r: 8;
        opacity: 0.8;
      }
      100% {
        r: 10;
        opacity: 1;
      }
    }
  </style>
  
  <!-- Background pattern -->
  <g opacity="0.1">
    <circle cx="60" cy="60" r="50" fill="none" stroke="#00FFFF" stroke-width="0.5"/>
    <circle cx="60" cy="60" r="40" fill="none" stroke="#00FFFF" stroke-width="0.5"/>
    <circle cx="60" cy="60" r="30" fill="none" stroke="#00FFFF" stroke-width="0.5"/>
    <circle cx="60" cy="60" r="20" fill="none" stroke="#00FFFF" stroke-width="0.5"/>
  </g>
  
  <!-- Orbital ring -->
  <g class="ring" transform-origin="60 60">
    <ellipse cx="60" cy="60" rx="45" ry="25" fill="none" stroke="#00BFFF" stroke-width="0.5" stroke-dasharray="3,3"/>
  </g>
  
  <!-- Main molecular structure -->
  <g class="molecule" transform-origin="60 60">
    <!-- Electron orbits -->
    <circle class="electron-path" cx="60" cy="60" r="18" fill="none" stroke="#00FFFF" stroke-width="0.5" opacity="0.3"/>
    
    <!-- Central atom with inner spin -->
    <g class="molecule-inner" transform-origin="60 60">
      <circle cx="60" cy="60" r="10" fill="url(#atomGradient1)" class="atom"/>
      
      <!-- Electrons -->
      <circle class="electron" cx="60" cy="42" r="2" fill="#FFFFFF" filter="url(#atomGlow)"/>
      <circle class="electron" cx="60" cy="42" r="2" fill="#FFFFFF" filter="url(#atomGlow)"/>
      <circle class="electron" cx="60" cy="42" r="2" fill="#FFFFFF" filter="url(#atomGlow)"/>
    </g>
    
    <!-- Bonds as glowing lines -->
    <line x1="60" y1="60" x2="30" y2="40" stroke="url(#bondGradient)" stroke-width="2" class="bond"/>
    <line x1="60" y1="60" x2="90" y2="40" stroke="url(#bondGradient)" stroke-width="2" class="bond"/>
    <line x1="60" y1="60" x2="30" y2="80" stroke="url(#bondGradient)" stroke-width="2" class="bond"/>
    <line x1="60" y1="60" x2="90" y2="80" stroke="url(#bondGradient)" stroke-width="2" class="bond"/>
    
    <!-- Outer atoms -->
    <circle cx="30" cy="40" r="8" fill="url(#atomGradient2)" class="atom"/>
    <circle cx="90" cy="40" r="8" fill="url(#atomGradient2)" class="atom"/>
    <circle cx="30" cy="80" r="8" fill="url(#atomGradient2)" class="atom"/>
    <circle cx="90" cy="80" r="8" fill="url(#atomGradient2)" class="atom"/>
    
    <!-- Data connections -->
    <g opacity="0.5">
      <path d="M30,40 Q60,20 90,40" fill="none" stroke="#00FFFF" stroke-width="0.5" stroke-dasharray="2,2"/>
      <path d="M30,80 Q60,100 90,80" fill="none" stroke="#00FFFF" stroke-width="0.5" stroke-dasharray="2,2"/>
    </g>
  </g>
</svg>
'''

# Futuristic science mascot animation with CSS
SCIENCE_MASCOT_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <defs>
    <linearGradient id="hologramGradient" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.7"/>
    </linearGradient>
    
    <linearGradient id="flaskGradient" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#00BFFF" stop-opacity="0.9"/>
      <stop offset="100%" stop-color="#00FFFF" stop-opacity="0.7"/>
    </linearGradient>
    
    <filter id="glow" x="-30%" y="-30%" width="160%" height="160%">
      <feGaussianBlur stdDeviation="3" result="blur"/>
      <feComposite in="SourceGraphic" in2="blur" operator="over"/>
    </filter>
    
    <clipPath id="flaskClip">
      <path d="M40,70 Q60,65 80,70 L80,100 L40,100 Z" />
    </clipPath>
  </defs>
  
  <style>
    .flask-liquid {
      animation: bubbles 2s ease-in-out infinite alternate;
    }
    .bubble {
      animation: float 3s ease-in-out infinite;
      opacity: 0.8;
      filter: url(#glow);
    }
    .bubble:nth-child(2) {
      animation-delay: 0.5s;
    }
    .bubble:nth-child(3) {
      animation-delay: 1s;
    }
    .circuit-line {
      stroke-dasharray: 10;
      animation: dash 20s linear infinite;
    }
    .circuit-line:nth-child(2) {
      animation-delay: 2s;
    }
    .circuit-line:nth-child(3) {
      animation-delay: 4s;
    }
    .mascot-eyes {
      animation: blink 4s ease-in-out infinite;
    }
    .hologram-scan {
      animation: scan 2s linear infinite;
      opacity: 0.5;
    }
    .data-pulse {
      animation: pulse 2s ease-in-out infinite;
    }
    
    @keyframes scan {
      0% { transform: translateY(0); opacity: 0; }
      50% { opacity: 0.5; }
      100% { transform: translateY(30px); opacity: 0; }
    }
    @keyframes pulse {
      0%, 100% { opacity: 0.5; }
      50% { opacity: 1; }
    }
    @keyframes blink {
      0%, 96%, 98% {
        transform: scaleY(1);
      }
      97% {
        transform: scaleY(0.1);
      }
    }
    @keyframes dash {
      to {
        stroke-dashoffset: 200;
      }
    }
    @keyframes bubbles {
      0% {
        d: path('M40,70 Q60,60 80,70 L80,100 L40,100 Z');
      }
      100% {
        d: path('M40,70 Q60,80 80,70 L80,100 L40,100 Z');
      }
    }
    @keyframes float {
      0%, 100% {
        transform: translateY(0);
      }
      50% {
        transform: translateY(-10px);
      }
    }
  </style>
  
  <!-- Background circuit patterns -->
  <g opacity="0.2">
    <path class="circuit-line" d="M10,50 L30,50 L30,70 L50,70" fill="none" stroke="#00FFFF" stroke-width="1"/>
    <path class="circuit-line" d="M100,20 L80,20 L80,40 L60,40" fill="none" stroke="#00FFFF" stroke-width="1"/>
    <path class="circuit-line" d="M20,100 L20,80 L40,80 L40,60" fill="none" stroke="#00FFFF" stroke-width="1"/>
  </g>
  
  <!-- Futuristic Lab flask with glowing edge -->
  <path d="M40,40 L40,70 Q60,65 80,70 L80,40 L75,40 L75,30 L45,30 L45,40 Z" fill="rgba(20, 30, 40, 0.7)" stroke="#00BFFF" stroke-width="1.5" filter="url(#glow)"/>
  
  <!-- Flask liquid with animated waves -->
  <path class="flask-liquid" d="M40,70 Q60,65 80,70 L80,100 L40,100 Z" fill="url(#flaskGradient)" filter="url(#glow)"/>
  
  <!-- Hologram scan effect -->
  <rect class="hologram-scan" x="40" y="70" width="40" height="2" fill="#00FFFF" clip-path="url(#flaskClip)"/>
  
  <!-- Glowing Bubbles -->
  <circle class="bubble" cx="50" cy="80" r="3" fill="#FFFFFF"/>
  <circle class="bubble" cx="65" cy="85" r="2" fill="#FFFFFF"/>
  <circle class="bubble" cx="60" cy="75" r="4" fill="#FFFFFF"/>
  
  <!-- Futuristic Mascot face (hologram style) -->
  <circle cx="60" cy="55" r="15" fill="none" stroke="url(#hologramGradient)" stroke-width="1.5" filter="url(#glow)"/>
  
  <!-- Circuit patterns on face -->
  <path d="M50,55 L45,55 M70,55 L75,55" fill="none" stroke="#00FFFF" stroke-width="0.5" opacity="0.7"/>
  <path d="M60,40 L60,45" fill="none" stroke="#00FFFF" stroke-width="0.5" opacity="0.7"/>
  
  <!-- Mascot eyes (futuristic) -->
  <g class="mascot-eyes" transform-origin="60 52">
    <circle cx="53" cy="52" r="2.5" fill="#00FFFF" filter="url(#glow)"/>
    <circle cx="67" cy="52" r="2.5" fill="#00FFFF" filter="url(#glow)"/>
  </g>
  
  <!-- Mascot smile (data stream) -->
  <path class="data-pulse" d="M53,60 Q60,65 67,60" fill="none" stroke="#00FFFF" stroke-width="1.5" stroke-linecap="round" filter="url(#glow)"/>
  
  <!-- Futuristic visor/glasses -->
  <path d="M45,52 L75,52" fill="none" stroke="#00FFFF" stroke-width="1" opacity="0.8"/>
  <path d="M45,52 L48,48 L72,48 L75,52" fill="none" stroke="#00FFFF" stroke-width="1" opacity="0.8"/>
  
  <!-- Data points -->
  <circle class="data-pulse" cx="45" cy="52" r="1" fill="#00FFFF"/>
  <circle class="data-pulse" cx="75" cy="52" r="1" fill="#00FFFF"/>
  <circle class="data-pulse" cx="48" cy="48" r="1" fill="#00FFFF"/>
  <circle class="data-pulse" cx="72" cy="48" r="1" fill="#00FFFF"/>
</svg>
'''

def svg_to_b64(svg_str: str) -> str:
    """Convert SVG string to base64 for embedding in HTML."""
    return base64.b64encode(svg_str.encode('utf-8')).decode('utf-8')

def get_animation_html(svg_str: str, width: int = 120, height: int = 120, 
                      message: str = "Processing...") -> str:
    """Convert SVG animation to HTML with message."""
    # Generate a unique ID for this animation to avoid conflicts
    import uuid
    unique_id = uuid.uuid4().hex
    
    # Using f-string instead of format() to avoid CSS format conflicts
    html = f'''
    <div style="display: flex; align-items: center; margin: 1.5rem 0; 
              background: linear-gradient(90deg, rgba(14, 17, 23, 0.8), rgba(30, 37, 48, 0.8)); 
              border-radius: 10px; 
              padding: 15px;
              border: 1px solid rgba(0, 191, 255, 0.2);
              box-shadow: 0 0 15px rgba(0, 0, 0, 0.3);">
        <div style="filter: drop-shadow(0 0 8px rgba(0, 191, 255, 0.7)); width: {width}px; height: {height}px;">
            <div id="svg-container-{unique_id}"></div>
        </div>
        <div style="margin-left: 1.5rem; font-family: 'Rajdhani', sans-serif; font-size: 1.2rem; 
                   color: #00BFFF;
                   animation: pulse-{unique_id} 2s infinite alternate;">
            {message}
            <span class="loading-dots-{unique_id}"></span>
        </div>
    </div>
    
    <style>
    @keyframes pulse-{unique_id} {{
        0% {{ opacity: 0.8; }}
        100% {{ opacity: 1; }}
    }}
    .loading-dots-{unique_id}:after {{
        content: '.';
        animation: dots-{unique_id} 1.5s steps(5, end) infinite;
    }}
    @keyframes dots-{unique_id} {{
        0%, 20% {{ content: '.'; }}
        40% {{ content: '..'; }}
        60% {{ content: '...'; }}
        80%, 100% {{ content: ''; }}
    }}
    </style>
    
    <script>
        (function() {{
            const svgContainer = document.getElementById('svg-container-{unique_id}');
            if (svgContainer) {{
                svgContainer.innerHTML = '{svg_str.replace("'", "&#39;")}';
            }}
        }})();
    </script>
    '''
    
    return html

def dna_loader(message: str = "Analyzing DNA sequence...") -> None:
    """Display DNA helix animation loader."""
    st.markdown(get_animation_html(DNA_HELIX_SVG, message=message), unsafe_allow_html=True)

def protein_loader(message: str = "Analyzing protein structure...") -> None:
    """Display protein folding animation loader."""
    st.markdown(get_animation_html(PROTEIN_FOLDING_SVG, message=message), unsafe_allow_html=True)

def molecule_loader(message: str = "Processing molecular data...") -> None:
    """Display molecule spinning animation loader."""
    st.markdown(get_animation_html(MOLECULE_SPIN_SVG, message=message), unsafe_allow_html=True)

def mascot_loader(message: str = "Your friendly science assistant is working...") -> None:
    """Display science mascot animation loader."""
    st.markdown(get_animation_html(SCIENCE_MASCOT_SVG, message=message), unsafe_allow_html=True)

def loading_animation_context(animation_type: str = "mascot", message: str = ""):
    """Context manager for loading animations."""
    placeholder = st.empty()
    
    animation_map = {
        "dna": (dna_loader, "Processing genetic data..."),
        "protein": (protein_loader, "Analyzing protein structure..."),
        "molecule": (molecule_loader, "Processing molecular data..."),
        "mascot": (mascot_loader, "Your friendly science assistant is working..."),
    }
    
    loader_fn, default_msg = animation_map.get(animation_type, animation_map["mascot"])
    
    class AnimationContext:
        def __enter__(self):
            with placeholder.container():
                # Use message if provided, otherwise use default message
                display_message = message if message else default_msg
                loader_fn(display_message)
            return placeholder
            
        def __exit__(self, exc_type, exc_val, exc_tb):
            placeholder.empty()
    
    return AnimationContext()

def with_loading_animation(animation_type: str = "mascot", message: str = ""):
    """Decorator for functions to show loading animation."""
    def decorator(func):
        def wrapper(*args, **kwargs):
            with loading_animation_context(animation_type, message):
                time.sleep(0.5)  # Small delay to ensure animation is visible
                return func(*args, **kwargs)
        return wrapper
    return decorator