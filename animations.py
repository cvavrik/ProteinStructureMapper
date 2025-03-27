"""
Animations module for the protein structure analysis application.
This module provides playful loading animations with scientific mascots.
"""

import streamlit as st
import time
import base64
from typing import List, Optional, Callable, Any

# SVG DNA helix animation
DNA_HELIX_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <style>
    .dna-helix {
      stroke-dasharray: 20;
      animation: dash 2s linear infinite;
    }
    .dna-ladder1 {
      animation: rotate 3s linear infinite;
    }
    .dna-ladder2 {
      animation: rotate 3s linear infinite reverse;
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
  <g transform="translate(60, 60)">
    <path class="dna-helix" d="M0,-50 C 20,-30 -20,30 0,50" fill="none" stroke="#ff6b6b" stroke-width="2"/>
    <path class="dna-helix" d="M0,-50 C -20,-30 20,30 0,50" fill="none" stroke="#4ecdc4" stroke-width="2"/>
    
    <!-- DNA ladders (base pairs) -->
    <g class="dna-ladder1">
      <line x1="-10" y1="-40" x2="10" y2="-40" stroke="#f9a826" stroke-width="2"/>
      <line x1="-12" y1="-20" x2="12" y2="-20" stroke="#a3de83" stroke-width="2"/>
      <line x1="-10" y1="0" x2="10" y2="0" stroke="#f9a826" stroke-width="2"/>
      <line x1="-12" y1="20" x2="12" y2="20" stroke="#a3de83" stroke-width="2"/>
      <line x1="-10" y1="40" x2="10" y2="40" stroke="#f9a826" stroke-width="2"/>
    </g>
    
    <g class="dna-ladder2">
      <circle cx="-12" cy="-30" r="3" fill="#3a86ff"/>
      <circle cx="12" cy="-30" r="3" fill="#8338ec"/>
      <circle cx="-10" cy="-10" r="3" fill="#3a86ff"/>
      <circle cx="10" cy="-10" r="3" fill="#8338ec"/>
      <circle cx="-12" cy="10" r="3" fill="#3a86ff"/>
      <circle cx="12" cy="10" r="3" fill="#8338ec"/>
      <circle cx="-10" cy="30" r="3" fill="#3a86ff"/>
      <circle cx="10" cy="30" r="3" fill="#8338ec"/>
    </g>
  </g>
</svg>
'''

# SVG Protein folding animation
PROTEIN_FOLDING_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <style>
    .amino-acid {
      animation: pulse 2s infinite alternate;
    }
    .bond {
      animation: dash 3s linear infinite;
      stroke-dasharray: 4;
    }
    @keyframes pulse {
      0% {
        r: 5;
      }
      100% {
        r: 6;
      }
    }
    @keyframes dash {
      to {
        stroke-dashoffset: 8;
      }
    }
    .folding {
      animation: fold 4s ease-in-out infinite alternate;
    }
    @keyframes fold {
      0% {
        transform: rotate(0deg);
      }
      100% {
        transform: rotate(180deg);
      }
    }
  </style>
  
  <!-- Protein backbone -->
  <g class="folding" transform-origin="60 60">
    <path d="M30,30 Q45,35 60,50 T90,80" fill="none" stroke="#2b6cb0" stroke-width="2" class="bond"/>
    
    <!-- Amino acids -->
    <circle cx="30" cy="30" r="5" fill="#3182ce" class="amino-acid"/>
    <circle cx="45" cy="35" r="5" fill="#4299e1" class="amino-acid"/>
    <circle cx="60" cy="50" r="5" fill="#63b3ed" class="amino-acid"/>
    <circle cx="75" cy="65" r="5" fill="#4299e1" class="amino-acid"/>
    <circle cx="90" cy="80" r="5" fill="#3182ce" class="amino-acid"/>
    
    <!-- Side chains -->
    <line x1="30" y1="30" x2="25" y2="20" stroke="#fc8181" stroke-width="2"/>
    <circle cx="25" cy="20" r="3" fill="#fc8181"/>
    
    <line x1="60" y1="50" x2="70" y2="45" stroke="#68d391" stroke-width="2"/>
    <circle cx="70" cy="45" r="3" fill="#68d391"/>
    
    <line x1="90" y1="80" x2="95" y2="90" stroke="#b794f4" stroke-width="2"/>
    <circle cx="95" cy="90" r="3" fill="#b794f4"/>
  </g>
</svg>
'''

# SVG Molecule spinning animation
MOLECULE_SPIN_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <style>
    .molecule {
      animation: spin 4s linear infinite;
    }
    @keyframes spin {
      0% {
        transform: rotate(0deg);
      }
      100% {
        transform: rotate(360deg);
      }
    }
    .atom {
      animation: pulse 1.5s infinite alternate ease-in-out;
    }
    @keyframes pulse {
      0% {
        r: 8;
      }
      100% {
        r: 10;
      }
    }
  </style>
  
  <g class="molecule" transform-origin="60 60">
    <!-- Central carbon atom -->
    <circle cx="60" cy="60" r="10" fill="#5a67d8" class="atom"/>
    
    <!-- Bonds and surrounding atoms -->
    <line x1="60" y1="60" x2="30" y2="40" stroke="#4c51bf" stroke-width="2"/>
    <circle cx="30" cy="40" r="8" fill="#7f9cf5" class="atom"/>
    
    <line x1="60" y1="60" x2="90" y2="40" stroke="#4c51bf" stroke-width="2"/>
    <circle cx="90" cy="40" r="8" fill="#7f9cf5" class="atom"/>
    
    <line x1="60" y1="60" x2="30" y2="80" stroke="#4c51bf" stroke-width="2"/>
    <circle cx="30" cy="80" r="8" fill="#7f9cf5" class="atom"/>
    
    <line x1="60" y1="60" x2="90" y2="80" stroke="#4c51bf" stroke-width="2"/>
    <circle cx="90" cy="80" r="8" fill="#7f9cf5" class="atom"/>
  </g>
</svg>
'''

# Science mascot animation with CSS
SCIENCE_MASCOT_SVG = '''
<svg width="120" height="120" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">
  <style>
    .flask-liquid {
      animation: bubbles 2s ease-in-out infinite alternate;
    }
    .bubble {
      animation: float 3s ease-in-out infinite;
      opacity: 0.7;
    }
    .bubble:nth-child(2) {
      animation-delay: 0.5s;
    }
    .bubble:nth-child(3) {
      animation-delay: 1s;
    }
    .mascot-eyes {
      animation: blink 4s ease-in-out infinite;
    }
    @keyframes blink {
      0%, 96%, 98% {
        transform: scaleY(1);
      }
      97% {
        transform: scaleY(0.1);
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
  
  <!-- Lab flask -->
  <path d="M40,40 L40,70 Q60,65 80,70 L80,40 L75,40 L75,30 L45,30 L45,40 Z" fill="#ddd" stroke="#333" stroke-width="2"/>
  
  <!-- Flask liquid -->
  <path class="flask-liquid" d="M40,70 Q60,65 80,70 L80,100 L40,100 Z" fill="#4fd1c5" stroke="#319795" stroke-width="1"/>
  
  <!-- Bubbles -->
  <circle class="bubble" cx="50" cy="80" r="3" fill="#fff"/>
  <circle class="bubble" cx="65" cy="85" r="2" fill="#fff"/>
  <circle class="bubble" cx="60" cy="75" r="4" fill="#fff"/>
  
  <!-- Mascot face -->
  <circle cx="60" cy="55" r="15" fill="#fbd38d"/>
  
  <!-- Mascot eyes -->
  <g class="mascot-eyes" transform-origin="60 52">
    <circle cx="53" cy="52" r="2.5" fill="#1a202c"/>
    <circle cx="67" cy="52" r="2.5" fill="#1a202c"/>
  </g>
  
  <!-- Mascot smile -->
  <path d="M53,60 Q60,65 67,60" fill="none" stroke="#1a202c" stroke-width="1.5" stroke-linecap="round"/>
  
  <!-- Mascot glasses -->
  <circle cx="53" cy="52" r="5" fill="none" stroke="#1a202c" stroke-width="1"/>
  <circle cx="67" cy="52" r="5" fill="none" stroke="#1a202c" stroke-width="1"/>
  <line x1="58" y1="52" x2="62" y2="52" stroke="#1a202c" stroke-width="1"/>
</svg>
'''

def svg_to_b64(svg_str: str) -> str:
    """Convert SVG string to base64 for embedding in HTML."""
    return base64.b64encode(svg_str.encode('utf-8')).decode('utf-8')

def get_animation_html(svg_str: str, width: int = 120, height: int = 120, 
                      message: str = "Processing...") -> str:
    """Convert SVG animation to HTML with message."""
    b64_svg = svg_to_b64(svg_str)
    html = f'''
    <div style="display: flex; align-items: center; margin: 1rem 0;">
        <img src="data:image/svg+xml;base64,{b64_svg}" width="{width}" height="{height}">
        <div style="margin-left: 1rem; font-size: 1.2rem; color: #3182ce;">
            {message}
        </div>
    </div>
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

def loading_animation_context(animation_type: str = "mascot", message: str = None):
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
                loader_fn(message if message else default_msg)
            return placeholder
            
        def __exit__(self, exc_type, exc_val, exc_tb):
            placeholder.empty()
    
    return AnimationContext()

def with_loading_animation(animation_type: str = "mascot", message: str = None):
    """Decorator for functions to show loading animation."""
    def decorator(func):
        def wrapper(*args, **kwargs):
            with loading_animation_context(animation_type, message):
                time.sleep(0.5)  # Small delay to ensure animation is visible
                return func(*args, **kwargs)
        return wrapper
    return decorator