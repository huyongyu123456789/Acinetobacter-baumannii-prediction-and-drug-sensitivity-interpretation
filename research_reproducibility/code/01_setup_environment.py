#!/usr/bin/env python3
"""
01_setup_environment.py
环境配置脚本 / Environment Setup Script

功能：安装所需Python包，验证环境配置
Purpose: Install required packages and verify environment setup

作者/Author: Yongyu Hu
日期/Date: 2026-06-08
"""

import subprocess
import sys

# 所需包列表 / Required packages
REQUIRED_PACKAGES = [
    'xgboost>=1.7',
    'scikit-learn>=1.3',
    'pandas>=2.0',
    'numpy>=1.24',
    'scipy>=1.10',
    'matplotlib>=3.7',
    'seaborn>=0.12',
    'joblib>=1.3',
    'statsmodels>=0.14',
]

def install_packages():
    """安装所需包 / Install required packages"""
    for pkg in REQUIRED_PACKAGES:
        print(f"Installing {pkg}...")
        subprocess.check_call([sys.executable, '-m', 'pip', 'install', pkg, '-q'])
    print("All packages installed successfully.")

def verify_environment():
    """验证环境 / Verify environment"""
    import xgboost as xgb
    import sklearn
    import pandas as pd
    import numpy as np
    
    print(f"Python: {sys.version}")
    print(f"XGBoost: {xgb.__version__}")
    print(f"scikit-learn: {sklearn.__version__}")
    print(f"pandas: {pd.__version__}")
    print(f"numpy: {np.__version__}")
    print("Environment verification passed.")

if __name__ == '__main__':
    install_packages()
    verify_environment()
