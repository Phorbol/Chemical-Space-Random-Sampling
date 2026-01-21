#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
RECIO-ZeoGen v7.1 (Dual Repulsion Edition)
双重排斥修正版
[更新点]
1. 力场升级：区分 Si-Si, O-O, Si-O 的排斥半径。
   - Si-Si: 距离 < 2.8 A 时触发强排斥 (正常 ~3.1 A)
   - O-O:   距离 < 2.2 A 时触发强排斥 (正常 ~2.6 A)
2. 保持 v7.0 的务实策略：强制边数平衡，确保 SiO2 计量比。
"""

import numpy as np
import random
from scipy.spatial import cKDTree
from collections import defaultdict
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.optimize import FIRE

# ==========================================
# 1. 元素特异性力场 (Species-Specific ForceField)
# ==========================================
class ZeoliteDualRepulsionCalculator(Calculator):
    implemented_properties = ['energy', 'forces']

    def __init__(self, bonds_list, r0=1.61, k_bond=15.0, k_rep=15.0):
        super().__init__()
        self.bonds = np.array(bonds_list)
        self.bond_set = set()
        if len(self.bonds) > 0:
            for b in self.bonds:
                self.bond_set.add(tuple(sorted((b[0], b[1]))))
        
        self.r0 = r0          # Si-O 键长目标
        self.k_bond = k_bond  # 键强
        self.k_rep = k_rep    # 排斥强度
        
        # 设定最大的搜索半径 (覆盖 Si-Si 的排斥需求)
        self.r_cut_max = 3.0 
        
        # 定义不同原子对的“安全距离” (小于此距离触发排斥)
        # 键合的 Si-O 不在此列
        self.cutoff_sisi = 2.8  # Si-Si 正常约 3.1
        self.cutoff_oo   = 2.2  # O-O 正常约 2.6
        self.cutoff_sio  = 1.5  # 非键合 Si-O

    def calculate(self, atoms=None, properties=['energy'], system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        pos = atoms.get_positions()
        symbols = atoms.get_chemical_symbols() # 获取原子类型
        cell = atoms.get_cell()
        inv_cell = np.linalg.inv(cell)
        
        energy = 0.0
        forces = np.zeros_like(pos)
        
        # --- Part A: Si-O 键合力 (Harmonic) ---
        if len(self.bonds) > 0:
            p1 = pos[self.bonds[:, 0]]
            p2 = pos[self.bonds[:, 1]]
            diff = p2 - p1
            d_frac = np.dot(diff, inv_cell)
            d_frac -= np.round(d_frac)
            diff_cart = np.dot(d_frac, cell)
            dists = np.linalg.norm(diff_cart, axis=1) + 1e-8
            
            delta = dists - self.r0
            energy += 0.5 * self.k_bond * np.sum(delta**2)
            f_mag = -self.k_bond * delta / dists
            f_vec = diff_cart * f_mag[:, np.newaxis]
            
            np.add.at(forces, self.bonds[:, 0], -f_vec)
            np.add.at(forces, self.bonds[:, 1], f_vec)
        
        # --- Part B: 元素特异性排斥 (Dual Repulsion) ---
        tree = cKDTree(pos)
        # 使用最大的 Si-Si 需求作为搜索半径
        pairs = tree.query_pairs(r=self.r_cut_max)
        
        for i, j in pairs:
            # 跳过已成键的 Si-O
            if tuple(sorted((i, j))) in self.bond_set: continue
            
            # 识别原子对类型
            s1, s2 = symbols[i], symbols[j]
            pair_type = tuple(sorted((s1, s2)))
            
            # 设定当前对的排斥阈值
            current_cutoff = 0.0
            if pair_type == ('Si', 'Si'):
                current_cutoff = self.cutoff_sisi
            elif pair_type == ('O', 'O'):
                current_cutoff = self.cutoff_oo
            else: # ('O', 'Si') 非键合
                current_cutoff = self.cutoff_sio
            
            # 计算距离
            d_vec = pos[j] - pos[i]
            d_frac = np.dot(d_vec, inv_cell)
            d_frac -= np.round(d_frac)
            d_vec = np.dot(d_frac, cell)
            r = np.linalg.norm(d_vec)
            if r < 0.05: r = 0.05 # 防止除零
            
            # 只有当距离小于特定阈值时才排斥
            if r < current_cutoff:
                # Soft Sphere Potential: E = k * (rc / r)^4
                # 这样可以保证在 cutoff 处能量平滑衰减
                scale = (current_cutoff / r)
                term = scale ** 4
                
                energy += self.k_rep * term
                # F = 4 * k * (rc^4 / r^5) * (vec/r)
                f_scalar = (4 * self.k_rep * term / r**2)
                f_rep = f_scalar * d_vec
                
                forces[i] -= f_rep
                forces[j] += f_rep
        
        # Force Cap (防爆)
        max_f = 20.0
        f_norms = np.linalg.norm(forces, axis=1)
        large = f_norms > max_f
        if np.any(large):
            forces[large] *= (max_f / f_norms[large])[:, None]
            
        self.results['energy'] = energy
        self.results['forces'] = forces

# ==========================================
# 2. 生成器逻辑 (复用 v7.0 务实策略)
# ==========================================
class ZeolitePragmatistV7:
    def __init__(self):
        pass

    def _tpms(self, r, cell_dims, coeffs, t, ani):
        """
        通用傅里叶曲面生成器 (Universal Fourier Surface Generator)
        coeffs: 列表，包含 [w_P, w_D, w_G, w_IWP, w_Neo, w_2X] 的权重
        """
        x, y, z = r[:,0], r[:,1], r[:,2]
        a, b, c = cell_dims
        
        # 基础频率 k
        kx, ky, kz = 2*np.pi/a, 2*np.pi/b, 2*np.pi/c
        sx, sy, sz = ani
        X, Y, Z = kx*x*sx, ky*y*sy, kz*z*sz
        
        # 预计算常用三角函数值，加速计算
        cX, cY, cZ = np.cos(X), np.cos(Y), np.cos(Z)
        sX, sY, sZ = np.sin(X), np.sin(Y), np.sin(Z)
        c2X, c2Y, c2Z = np.cos(2*X), np.cos(2*Y), np.cos(2*Z) # 二倍频
        
        val = 0.0
        
        # 1. Primitive (P)
        if abs(coeffs[0]) > 1e-3:
            val += coeffs[0] * (cX + cY + cZ)
            
        # 2. Diamond (D)
        if abs(coeffs[1]) > 1e-3:
            # D曲面的标准形式
            val += coeffs[1] * (cX*cY*cZ - sX*sY*sZ)
            
        # 3. Gyroid (G)
        if abs(coeffs[2]) > 1e-3:
            val += coeffs[2] * (sX*cY + sY*cZ + sZ*cX)
            
        # 4. I-WP (体心立方类) - 引入二倍频
        if abs(coeffs[3]) > 1e-3:
            term_iwp = 2*(cX*cY + cY*cZ + cZ*cX) - (c2X + c2Y + c2Z)
            val += coeffs[3] * term_iwp
            
        # 5. Neovius (C(P))
        if abs(coeffs[4]) > 1e-3:
            term_neo = 3*(cX + cY + cZ) + 4*(cX*cY*cZ)
            val += coeffs[4] * term_neo
            
        # 6. 纯二倍频 P (P2) - 用于制造超微孔
        if abs(coeffs[5]) > 1e-3:
            val += coeffs[5] * (c2X + c2Y + c2Z)

        return val

    def _sample_weights(self, rng, mode='mixed'):
        """
        智能权重采样器
        mode: 
            'pure': 只生成纯基函数 (One-hot)
            'mixed': 生成混合流形 (Dirichlet)
            'hybrid': 30% 概率纯相，70% 概率混合 (推荐)
        """
        # 定义 6 个基函数的名称 (仅用于注释/理解)
        # 0:P, 1:D, 2:G, 3:I-WP, 4:Neovius, 5:2X
        n_bases = 6 
        
        if mode == 'hybrid':
            # 30% 概率探索纯粹的几何空间角落
            current_mode = 'pure' if rng.rand() < 0.3 else 'mixed'
        else:
            current_mode = mode
            
        if current_mode == 'pure':
            # 随机选一个基函数作为主角
            idx = rng.randint(0, n_bases)
            w = np.zeros(n_bases)
            w[idx] = 1.0
            # 可选：稍微加一点点扰动 (e.g. 0.95 Pure + 0.05 Noise) 增加物理真实感
            # 但如果你要数学上的纯粹，就保持 1.0
            return w
            
        elif current_mode == 'mixed':
            # Dirichlet 混合
            # alpha 值越小，越倾向于“稀疏混合”（即只有2-3个分量占主导）
            # alpha 值越大，越倾向于“平均混合”（所有分量都有份）
            
            # 策略：主要成分(P/D/G/IWP)概率高，高阶修饰项(Neo/2X)概率低
            alpha = [1.0, 1.0, 1.0, 1.0, 0.5, 0.5] 
            w = rng.dirichlet(alpha)
            
            # 随机符号翻转 (对于某些对称性，负系数很重要)
            signs = rng.choice([-1, 1], size=n_bases)
            return w * signs

    def generate(self, run_id):
        rng = np.random.RandomState()
        
        # 1. 广谱参数
        if rng.rand() < 0.1:
            L = rng.uniform(20, 35)
        else:
            L = rng.uniform(10.0, 16.0)
        cell_side = [L * rng.uniform(0.7, 1.3) for _ in range(3)]
        cell = [*cell_side, 90, 90, 90]
        cell_diag = np.diag(cell_side)

        w = self._sample_weights(rng, mode='hybrid')

        t = rng.uniform(-0.8, 0.8)
        ani = rng.uniform(0.8, 1.3, 3)
        dens = rng.uniform(15.0, 100.0) 
        
        n_t = int(np.prod(cell_side) / dens)
        if n_t < 4: return None, "Too small"

        # 2. 采样
        t_pos = []
        attempts = 0
        while len(t_pos) < n_t and attempts < 10000:
            r = np.dot(rng.rand(3), cell_diag)
            
            val = self._tpms(r.reshape(1,3), cell_side, w, t, ani)[0]
            if rng.rand() < np.exp(-(val-t)**2/0.5):
                # Si-Si 初始最小距离设为 2.2，留给后面优化
                if not t_pos or self._min_dist(r, np.array(t_pos), cell_diag) > 2.2:
                    t_pos.append(r)
            attempts += 1
        
        if len(t_pos) < n_t * 0.5: return None, "Sampling sparse"
        t_pos_arr = np.array(t_pos)
        
        # 3. 初始连接
        candidates, dist_map = self._get_candidates(t_pos_arr, cell_diag, k=24)
        
        # 4. 强制边数平衡 (E = 2N)
        target_edges = 2 * len(t_pos_arr)
        adj = defaultdict(set)
        
        # 初始连 3 条
        for i in range(len(t_pos_arr)):
            pool = sorted(candidates[i], key=lambda x: dist_map.get((i,x), 999))
            for target in pool[:3]:
                if target not in adj[i]:
                    adj[i].add(target)
                    adj[target].add(i)
        
        # 动态平衡
        for _ in range(5000):
            current_edges = sum([len(adj[i]) for i in adj]) // 2
            diff = current_edges - target_edges
            
            if diff == 0: break
            elif diff > 0:
                # 剪边：找配位数最高的
                high_deg = [i for i in adj if len(adj[i]) > 4]
                if not high_deg: high_deg = list(adj.keys())
                node = random.choice(high_deg)
                if not adj[node]: continue
                worst = max(adj[node], key=lambda x: dist_map.get(tuple(sorted((node,x))), 999))
                adj[node].remove(worst)
                adj[worst].remove(node)
            elif diff < 0:
                # 加边：找配位数最低的
                low_deg = [i for i in range(len(t_pos_arr)) if len(adj[i]) < 4]
                if not low_deg: low_deg = list(range(len(t_pos_arr)))
                node = random.choice(low_deg)
                
                # 找最近非邻居
                pool = candidates[node]
                best = None
                min_d = 999.0
                for t in pool:
                    if t not in adj[node]:
                        d = dist_map.get((node,t), 999)
                        if d < min_d:
                            min_d = d
                            best = t
                if best is not None:
                    adj[node].add(best)
                    adj[best].add(node)
                else: pass # 孤岛放弃治疗，保留现状

        # 5. 组装
        n_si = len(t_pos_arr)
        unique_edges = []
        for u in adj:
            for v in adj[u]:
                if u < v: unique_edges.append((u, v))
        
        o_pos = []
        bonds_for_calc = []
        inv_cell = np.linalg.inv(cell_diag)
        
        for u, v in unique_edges:
            p1 = t_pos_arr[u]
            p2 = t_pos_arr[v]
            diff = p2 - p1
            d_frac = np.dot(diff, inv_cell)
            d_frac -= np.round(d_frac)
            vec = np.dot(d_frac, cell_diag)
            mid = p1 + 0.5 * vec
            o_pos.append(mid)
            
            o_idx = n_si + len(o_pos) - 1
            bonds_for_calc.append([u, o_idx])
            bonds_for_calc.append([v, o_idx])
            
        final_atoms = Atoms('Si'*n_si + 'O'*len(o_pos),
                           positions=np.vstack([t_pos_arr, np.array(o_pos)]),
                           cell=cell, pbc=True)
        
        # 6. 优化 (使用新的双重排斥力场)
        try:
            final_atoms.calc = ZeoliteDualRepulsionCalculator(bonds_for_calc)
            dyn = FIRE(final_atoms, logfile=None)
            dyn.run(fmax=0.5, steps=120) # 多跑几步，让排斥力生效
        except Exception as e:
            # print(f"Opt Error: {e}") 
            pass
        
        final_atoms.wrap()
        
        # 7. 报告
        dists = final_atoms.get_all_distances(mic=True)
        # 简单统计配位数
        si_cns = []
        for i in range(n_si):
            d = dists[i]
            # 这里用 2.0 作为 Si-O 键长判定
            cn = np.sum((d < 2.0) & (d > 0.1))
            si_cns.append(cn)
        
        avg_cn = np.mean(si_cns) if si_cns else 0
        formula = final_atoms.get_chemical_formula()
        
        # 检查是否因为优化炸飞导致 O 跑远了，不再算作邻居
        # 如果是，AvgCN 会很低。
        status = "OK" if 3.5 < avg_cn < 4.5 else "DISTORTED"
        
        return final_atoms, f"{status} | {formula} | AvgCN={avg_cn:.2f}"

    def _min_dist(self, p, others, cell_diag):
        inv = np.linalg.inv(cell_diag)
        d = others - p
        df = np.dot(d, inv)
        df -= np.round(df)
        return np.min(np.linalg.norm(np.dot(df, cell_diag), axis=1))

    def _get_candidates(self, pos, cell_diag, k):
        images = []
        for x in [-1,0,1]:
            for y in [-1,0,1]:
                for z in [-1,0,1]:
                    shift = np.dot([x,y,z], cell_diag)
                    images.append(pos + shift)
        super_pos = np.vstack(images)
        tree = cKDTree(super_pos)
        dists, idxs = tree.query(pos, k=k+1)
        
        n = len(pos)
        candidates = defaultdict(list)
        dist_map = {}
        inv = np.linalg.inv(cell_diag)
        
        for i in range(n):
            for d, super_idx in zip(dists[i], idxs[i]):
                orig_j = super_idx % n
                if i == orig_j: continue
                vec = pos[orig_j] - pos[i]
                vf = np.dot(vec, inv)
                vf -= np.round(vf)
                real_d = np.linalg.norm(np.dot(vf, cell_diag))
                
                candidates[i].append(orig_j)
                dist_map[tuple(sorted((i, orig_j)))] = real_d
                dist_map[(i, orig_j)] = real_d
                dist_map[(orig_j, i)] = real_d
        return candidates, dist_map

# ==========================================
# 3. 运行脚本
# ==========================================
if __name__ == "__main__":
    from ase.io import write
    print(">>> RECIO-ZeoGen v7.1 (Dual Repulsion)")
    
    gen = ZeolitePragmatistV7()
    
    success_cnt = 0
    for i in range(20):
        atoms, msg = gen.generate(i)
        
        if atoms:
            success_cnt += 1
            name = f"zeo_v7_1_{success_cnt}.cif"
            write(name, atoms)
            print(f"[{i+1}] {name} -> {msg}")
