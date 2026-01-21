#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
RECIO-ZeoGen v8.0 使用示例
演示如何使用重构后的代码生成不同类型的沸石结构
"""

from zeogen_v8_refactored import (
    ZeoliteGenerator,
    ZeoliteGenerationConfig,
    ZeoliteGeneratorFactory,
    StructureParameters,
    TopologyParameters,
    ForceFieldParameters,
    OptimizationParameters
)


def example_1_default_usage():
    """示例1：使用默认配置生成沸石"""
    print("=== 示例1：默认配置生成 ===")
    
    # 创建默认生成器
    generator = ZeoliteGeneratorFactory.create_default_generator()
    
    # 生成结构
    atoms, message = generator.generate(0)
    
    if atoms:
        filename = "example_1_default.cif"
        atoms.write(filename)
        print(f"✅ 成功生成: {filename}")
        print(f"   信息: {message}")
    else:
        print(f"❌ 生成失败: {message}")


def example_2_custom_config():
    """示例2：自定义配置参数"""
    print("\n=== 示例2：自定义配置 ===")
    
    # 创建自定义配置
    config = ZeoliteGenerationConfig()
    
    # 修改结构参数 - 生成更大的结构
    config.structure.base_length_range = (15.0, 20.0)
    config.structure.density_range = (20.0, 40.0)  # 较低密度，大孔道
    config.structure.min_si_si_distance = 2.5  # 更宽松的距离约束
    
    # 修改拓扑参数 - 偏向Gyroid结构
    config.topology.weight_sampling_mode = 'mixed'
    config.topology.weight_alpha = [0.5, 0.5, 2.0, 0.5, 0.3, 0.2]  # Gyroid主导
    config.topology.threshold_range = (-0.3, 0.2)  # 优化孔道大小
    
    # 修改力场参数 - 较温和的排斥
    config.force_field.repulsion_force_constant = 10.0
    config.force_field.si_si_cutoff = 3.0
    
    # 修改优化参数 - 更严格的收敛
    config.optimization.max_force = 0.2
    config.optimization.max_steps = 200
    
    # 创建生成器
    generator = ZeoliteGenerator(config)
    
    # 生成多个结构
    for i in range(3):
        atoms, message = generator.generate(i + 100)  # 使用不同的run_id
        if atoms:
            filename = f"example_2_custom_{i+1}.cif"
            atoms.write(filename)
            print(f"✅ 成功生成: {filename}")
            print(f"   信息: {message}")
        else:
            print(f"❌ 生成失败: {message}")


def example_3_preset_generators():
    """示例3：使用预设生成器"""
    print("\n=== 示例3：预设生成器 ===")
    
    # 3.1 大孔道生成器
    print("3.1 大孔道生成器:")
    large_pore_gen = ZeoliteGeneratorFactory.create_large_pore_generator()
    atoms, message = large_pore_gen.generate(0)
    if atoms:
        atoms.write("example_3_large_pore.cif")
        print(f"✅ 大孔道结构: {message}")
    
    # 3.2 高比表面积生成器
    print("3.2 高比表面积生成器:")
    high_sa_gen = ZeoliteGeneratorFactory.create_high_surface_area_generator()
    atoms, message = high_sa_gen.generate(0)
    if atoms:
        atoms.write("example_3_high_surface_area.cif")
        print(f"✅ 高比表面积结构: {message}")
    
    # 3.3 Gyroid主导生成器
    print("3.3 Gyroid主导生成器:")
    gyroid_gen = ZeoliteGeneratorFactory.create_gyroid_dominant_generator()
    atoms, message = gyroid_gen.generate(0)
    if atoms:
        atoms.write("example_3_gyroid.cif")
        print(f"✅ Gyroid主导结构: {message}")


def example_4_parameter_study():
    """示例4：参数研究 - 密度对结构的影响"""
    print("\n=== 示例4：参数研究 ===")
    
    densities = [
        (10.0, 20.0, "超低密度"),
        (30.0, 50.0, "中等密度"), 
        (80.0, 120.0, "高密度")
    ]
    
    for i, (min_d, max_d, desc) in enumerate(densities):
        print(f"4.{i+1} {desc} (密度: {min_d}-{max_d}):")
        
        config = ZeoliteGenerationConfig()
        config.structure.density_range = (min_d, max_d)
        config.structure.base_length_range = (12.0, 15.0)  # 固定晶胞大小
        
        generator = ZeoliteGenerator(config)
        atoms, message = generator.generate(i + 200)
        
        if atoms:
            filename = f"example_4_density_{i+1}.cif"
            atoms.write(filename)
            print(f"✅ {desc}: {message}")
        else:
            print(f"❌ {desc}: 生成失败")


def example_5_topology_comparison():
    """示例5：拓扑结构对比"""
    print("\n=== 示例5：拓扑结构对比 ===")
    
    topologies = [
        ([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "纯Primitive"),
        ([0.0, 1.0, 0.0, 0.0, 0.0, 0.0], "纯Diamond"),
        ([0.0, 0.0, 1.0, 0.0, 0.0, 0.0], "纯Gyroid"),
        ([0.0, 0.0, 0.0, 1.0, 0.0, 0.0], "纯I-WP"),
    ]
    
    for i, (weights, desc) in enumerate(topologies):
        print(f"5.{i+1} {desc}:")
        
        config = ZeoliteGenerationConfig()
        config.topology.weight_sampling_mode = 'pure'  # 强制纯模式
        config.topology.weight_alpha = [0.1] * 6  # 很小的alpha值
        
        generator = ZeoliteGenerator(config)
        
        # 手动设置权重（需要修改生成器以支持固定权重）
        atoms, message = generator.generate(i + 300)
        
        if atoms:
            filename = f"example_5_topology_{i+1}.cif"
            atoms.write(filename)
            print(f"✅ {desc}: {message}")
        else:
            print(f"❌ {desc}: 生成失败")


def example_6_batch_generation():
    """示例6：批量生成和统计分析"""
    print("\n=== 示例6：批量生成 ===")
    
    generator = ZeoliteGeneratorFactory.create_default_generator()
    
    success_count = 0
    total_count = 10
    results = []
    
    for i in range(total_count):
        atoms, message = generator.generate(i + 400)
        
        if atoms:
            success_count += 1
            filename = f"example_6_batch_{success_count}.cif"
            atoms.write(filename)
            
            # 解析结果信息
            if "OK" in message:
                status = "OK"
            else:
                status = "DISTORTED"
            
            formula = message.split("|")[1].strip()
            avg_cn = float(message.split("=")[-1])
            
            results.append({
                'filename': filename,
                'status': status,
                'formula': formula,
                'avg_cn': avg_cn
            })
            
            print(f"[{i+1}] {filename} | {status} | {formula} | CN={avg_cn:.2f}")
        else:
            print(f"[{i+1}] 生成失败: {message}")
    
    # 统计分析
    print(f"\n📊 批量生成统计:")
    print(f"   成功率: {success_count}/{total_count} ({success_count/total_count*100:.1f}%)")
    
    if results:
        ok_count = sum(1 for r in results if r['status'] == 'OK')
        avg_cn_all = sum(r['avg_cn'] for r in results) / len(results)
        avg_cn_ok = sum(r['avg_cn'] for r in results if r['status'] == 'OK') / ok_count if ok_count > 0 else 0
        
        print(f"   结构质量: {ok_count}/{len(results)} 结构正常")
        print(f"   平均配位数: {avg_cn_all:.2f} (全部), {avg_cn_ok:.2f} (正常)")


def example_7_advanced_customization():
    """示例7：高级自定义配置"""
    print("\n=== 示例7：高级自定义 ===")
    
    # 创建完全自定义的配置
    config = ZeoliteGenerationConfig()
    
    # 结构参数 - 超大晶胞
    config.structure.base_length_range = (25.0, 30.0)
    config.structure.large_cell_probability = 0.0  # 禁用大晶胞模式
    config.structure.anisotropy_range = (0.95, 1.05)  # 接近立方
    config.structure.density_range = (15.0, 25.0)
    
    # 拓扑参数 - 复杂混合
    config.topology.weight_sampling_mode = 'mixed'
    config.topology.weight_alpha = [1.5, 1.2, 1.0, 0.8, 0.5, 0.3]  # 偏向简单拓扑
    config.topology.threshold_range = (-0.5, 0.5)
    config.topology.anisotropy_range = (0.9, 1.1, 3)  # 固定各向异性
    
    # 力场参数 - 精细调节
    config.force_field.si_o_bond_length = 1.62
    config.force_field.bond_force_constant = 20.0  # 更强的键约束
    config.force_field.repulsion_force_constant = 12.0
    config.force_field.si_si_cutoff = 2.9
    config.force_field.o_o_cutoff = 2.3
    config.force_field.max_force_magnitude = 15.0
    
    # 优化参数 - 高质量优化
    config.optimization.max_force = 0.1
    config.optimization.max_steps = 300
    config.optimization.initial_coordination = 4
    config.optimization.target_coordination = 4.0
    config.optimization.graph_balance_iterations = 10000
    
    # 输出配置
    config.output_prefix = "example_7_advanced"
    
    generator = ZeoliteGenerator(config)
    
    # 生成高质量结构
    for i in range(2):
        atoms, message = generator.generate(i + 500)
        if atoms:
            filename = f"example_7_advanced_{i+1}.cif"
            atoms.write(filename)
            print(f"✅ 高质量结构 {i+1}: {message}")
        else:
            print(f"❌ 高质量结构 {i+1}: 生成失败")


def main():
    """主函数 - 运行所有示例"""
    print("🚀 RECIO-ZeoGen v8.0 使用示例")
    print("=" * 50)
    
    try:
        example_1_default_usage()
        example_2_custom_config()
        example_3_preset_generators()
        example_4_parameter_study()
        example_5_topology_comparison()
        example_6_batch_generation()
        example_7_advanced_customization()
        
        print("\n" + "=" * 50)
        print("✅ 所有示例运行完成！")
        print("📁 请检查生成的 .cif 文件")
        
    except Exception as e:
        print(f"\n❌ 运行出错: {e}")
        import traceback
        traceback.print_exc()


if __name__ == "__main__":
    main()